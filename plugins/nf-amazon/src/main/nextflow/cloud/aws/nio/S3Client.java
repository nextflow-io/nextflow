/*
 * Copyright 2013-2026, Seqera Labs
 *
 * Licensed under the Apache License, Version 2.0 (the "License");
 * you may not use this file except in compliance with the License.
 * You may obtain a copy of the License at
 *
 *     http://www.apache.org/licenses/LICENSE-2.0
 *
 * Unless required by applicable law or agreed to in writing, software
 * distributed under the License is distributed on an "AS IS" BASIS,
 * WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
 * See the License for the specific language governing permissions and
 * limitations under the License.
 */

package nextflow.cloud.aws.nio;

import java.io.File;
import java.io.IOException;
import java.io.InputStream;
import java.io.InterruptedIOException;
import java.nio.file.*;
import java.nio.file.AccessDeniedException;
import java.nio.file.attribute.BasicFileAttributes;
import java.util.EnumSet;
import java.util.Queue;
import java.util.LinkedList;
import java.util.List;
import java.util.Properties;
import java.util.concurrent.*;
import java.util.function.Consumer;
import java.util.function.Supplier;

import nextflow.cloud.aws.nio.util.ExtendedS3TransferManager;
import nextflow.cloud.aws.nio.util.S3SyncClientConfiguration;
import nextflow.extension.FilesEx;
import nextflow.file.SkipDirOption;
import nextflow.cloud.aws.AwsClientFactory;
import nextflow.cloud.aws.nio.util.S3AsyncClientConfiguration;
import nextflow.cloud.aws.util.AwsHelper;
import nextflow.util.ThreadPoolManager;
import nextflow.util.Threads;
import org.slf4j.Logger;
import org.slf4j.LoggerFactory;
import software.amazon.awssdk.awscore.AwsRequestOverrideConfiguration;
import software.amazon.awssdk.awscore.exception.AwsServiceException;
import software.amazon.awssdk.core.ResponseInputStream;
import software.amazon.awssdk.core.exception.SdkException;
import software.amazon.awssdk.core.sync.RequestBody;
import software.amazon.awssdk.services.s3.model.*;
import software.amazon.awssdk.services.s3.paginators.ListObjectsV2Iterable;
import software.amazon.awssdk.transfer.s3.S3TransferManager;
import software.amazon.awssdk.transfer.s3.model.*;

/**
 * Client Amazon S3
 * @see software.amazon.awssdk.services.s3.S3Client
 */
public class S3Client {

    private static final Logger log = LoggerFactory.getLogger(S3Client.class);

    private software.amazon.awssdk.services.s3.S3Client client;

    // Semaphore to limit concurrent client connections when using virtual threads.
    private Semaphore semaphore;

    private ObjectCannedACL cannedAcl;

    private String kmsKeyId;

    private ServerSideEncryption storageEncryption;

    private ExtendedS3TransferManager transferManager;

    private ExecutorService transferPool;

    private Integer transferManagerThreads = 10;

    private Boolean isRequesterPaysEnabled = false;

    private String callerAccount;

    private AwsClientFactory factory;

    private Properties props;

    private boolean global;

    public S3Client(AwsClientFactory factory, Properties props, boolean global) {
        S3SyncClientConfiguration clientConfig = S3SyncClientConfiguration.create(props);
        this.factory = factory;
        this.props = props;
        this.global = global;
        this.client = factory.getS3Client(clientConfig, global);
        this.semaphore = Threads.useVirtual() ? new Semaphore(clientConfig.getMaxConnections()) : null;
        this.callerAccount = fetchCallerAccount();
    }

    /**
     * Perform an action that requires the S3 semaphore to limit concurrent connections.
     *
     * @param action
     */
    private <T> T runWithPermit(Supplier<T> action) {
        try {
            if (semaphore != null) semaphore.acquire();
            try {
                return action.get();
            } finally {
                if (semaphore != null) semaphore.release();
            }
        } catch (InterruptedException e) {
            Thread.currentThread().interrupt();
            throw new RuntimeException("Interrupted while acquiring S3 client semaphore", e);
        }
    }

    /**
     * AmazonS3Client#getS3AccountOwner() is not available in SDK v2.
     * The STSClient#getCallerIdentity returns the account, but it does not include the canonical ID required for ACLs.
     *
     * This function and the fetchCallerAccount() emulate the old behavior retrieving the canonicalId can only be
     * retrieved if the user owns a bucket.
     */
    public String getCallerAccount() {
        return callerAccount;
    }

    private String fetchCallerAccount() {
        try {
            List<Bucket> buckets = runWithPermit(() -> client.listBuckets(ListBucketsRequest.builder().maxBuckets(1).build()).buckets());
            if (buckets == null || buckets.isEmpty())
                return null;
            return getBucketAcl(buckets.get(0).name()).owner().id();
        } catch (Throwable e) {
            log.debug("Unable to fetch caller account - {} ", e.getMessage());
            return null;
        }
    }

    /**
     * @see software.amazon.awssdk.services.s3.S3Client#listBuckets()
     */
    public List<Bucket> listBuckets() throws IOException {
        try {
            return runWithPermit(() -> client.listBuckets().buckets());
        } catch (SdkException e) {
            throw convertAwsException(e, "listBuckets", null, null);
        }
    }

    /**
     * @see software.amazon.awssdk.services.s3.S3Client#listObjects(ListObjectsRequest)
     */
    public ListObjectsResponse listObjects(ListObjectsRequest request) throws IOException {
        try {
            return runWithPermit(() -> client.listObjects(request));
        } catch (SdkException e) {
            throw convertAwsException(e, "listObject", request.bucket(), request.prefix());
        }
    }

    /**
     * Convert an AWS SDK exception into the most appropriate {@link IOException} subtype
     * so callers can handle it via standard NIO semantics.
     *
     * The original {@code SdkException} is always attached as the cause for diagnostics.
     */
    // package-private for testing
    static IOException convertAwsException(SdkException e, String method, String bucket, String key) {
        final String s3path = (key != null && !key.isEmpty())
                ? "s3://" + bucket + "/" + key
                : "s3://" + (bucket != null ? bucket : "");
        final String message = String.format("Exception calling %s for %s", method, s3path);

        if (e instanceof NoSuchBucketException || e instanceof NoSuchKeyException) {
            final NoSuchFileException nsfe = new NoSuchFileException(s3path);
            nsfe.initCause(e);
            return nsfe;
        }

        if (e instanceof AwsServiceException) {
            final int code = ((AwsServiceException) e).statusCode();
            if (code == 404) {
                final NoSuchFileException nsfe = new NoSuchFileException(s3path);
                nsfe.initCause(e);
                return nsfe;
            }
            if (code == 401 || code == 403) {
                final AccessDeniedException ade = new AccessDeniedException(s3path, null, e.getMessage());
                ade.initCause(e);
                return ade;
            }
        }

        return new IOException(message, e);
    }

    /**
     * @see software.amazon.awssdk.services.s3.S3Client#getObject
     */
    public ResponseInputStream<GetObjectResponse> getObject(String bucketName, String key) throws IOException {
        GetObjectRequest.Builder reqBuilder = GetObjectRequest.builder().bucket(bucketName).key(key);
        if( this.isRequesterPaysEnabled )
            reqBuilder.requestPayer(RequestPayer.REQUESTER);
        try {
            return runWithPermit(() -> client.getObject(reqBuilder.build()));
        } catch (SdkException e) {
            throw convertAwsException(e, "getObject", bucketName, key);
        }
    }

    /**
     * Read a byte range (as carried by the request's {@code Range} header, e.g. {@code bytes=0-16383})
     * as a single ranged GET, returning the body bytes directly (no streaming).
     *
     * @see software.amazon.awssdk.services.s3.S3Client#getObjectAsBytes(GetObjectRequest)
     */
    public byte[] getObjectRange(GetObjectRequest request) throws IOException {
        // applied here rather than at the call site: `isRequesterPaysEnabled` is this client's
        // setting, and a caller building a request has no business knowing about it
        if( this.isRequesterPaysEnabled )
            request = request.toBuilder().requestPayer(RequestPayer.REQUESTER).build();
        final GetObjectRequest req = request;
        try {
            return runWithPermit(() -> client.getObjectAsBytes(req)).asByteArray();
        } catch (SdkException e) {
            throw convertAwsException(e, "getObjectRange", request.bucket(), request.key());
        }
    }

    /**
     * @see software.amazon.awssdk.services.s3.S3Client#putObject
     */
    public PutObjectResponse putObject(String bucket, String key, File file) throws IOException {
        PutObjectRequest.Builder builder = PutObjectRequest.builder().bucket(bucket).key(key);
        if( cannedAcl != null ) {
            log.trace("Setting canned ACL={}; bucket={}; key={}", cannedAcl, bucket, key);
            builder.acl(cannedAcl);
        }
        try {
            return runWithPermit(() -> client.putObject(builder.build(), file.toPath()));
        } catch (SdkException e) {
            throw convertAwsException(e, "putObject", bucket, key);
        }
    }

    /**
     * Makes the SDK retry a 409 on the conditional PUT below, which it does not do by default (its
     * retryable set is {@code {500,502,503,504}}). A 409 there is a concurrent conditional write:
     * S3 documents it as retryable, and it leaves the outcome undetermined. Retrying resolves that,
     * so the claim ends on a definitive 200 or 412 rather than a guess.
     *
     * <p>Scoped to this one request, and added to the strategy the client was built with, so the
     * configured {@code aws.client} retry settings and backoff are preserved.
     */
    private static final AwsRequestOverrideConfiguration RETRY_ON_CONFLICT = AwsRequestOverrideConfiguration.builder()
            .addPlugin(cfg -> cfg.overrideConfiguration(c -> c.retryStrategy(
                    r -> r.retryOnException(t -> t instanceof AwsServiceException && ((AwsServiceException) t).statusCode() == 409))))
            .build();

    /**
     * Atomically create an (empty) object only if it does not already exist, using a
     * conditional PUT ({@code If-None-Match: *}). Used as a cross-run lock primitive by
     * the global cloud cache.
     *
     * @return {@code true} if this caller created the object; {@code false} if it did not --
     *         see the error mapping below for the two cases that produce it.
     */
    public boolean putObjectIfAbsent(String bucket, String key) throws IOException {
        // The marker is an object in the user's bucket like any other, so it must carry the same
        // bucket-policy-relevant settings as every other write this client makes -- a policy of the
        // `deny unless s3:x-amz-server-side-encryption` kind would otherwise reject EVERY claim with
        // a 403, which `tryCreate` correctly refuses to read as "lost the race", so the run fails
        // with an error pointing nowhere near the cause. Tags and content type are deliberately not
        // applied: the marker carries no payload to describe, and it is cache infrastructure rather
        // than pipeline data, so a user's output tagging does not belong on it.
        PutObjectRequest.Builder builder = PutObjectRequest.builder()
                .bucket(bucket)
                .key(key)
                .ifNoneMatch("*");
        if( this.isRequesterPaysEnabled ) {
            builder.requestPayer(RequestPayer.REQUESTER);
        }
        if( cannedAcl != null ) {
            builder.acl(cannedAcl);
        }
        if( kmsKeyId != null ) {
            builder.ssekmsKeyId(kmsKeyId);
        }
        if( storageEncryption != null ) {
            builder.serverSideEncryption(storageEncryption);
        }
        // The storage class is a CLIENT-level default, not a property of the object being written:
        // `aws.client.storageClass` becomes `upload_storage_class`, which S3FileSystemProvider
        // applies to every other upload this client makes. A bucket policy conditioned on
        // s3:x-amz-storage-class -- the same class of policy the encryption note above is about --
        // would otherwise 403 every claim.
        final String storageClass = props.getProperty("upload_storage_class");
        if( storageClass != null ) {
            builder.storageClass(storageClass);
        }
        builder.overrideConfiguration(RETRY_ON_CONFLICT);
        try {
            runWithPermit(() -> client.putObject(builder.build(), RequestBody.empty()));
            return true;
        } catch (AwsServiceException e) {
            // 412: the object exists -- this caller lost the race. A 409 reaches here only after
            // the retries above were exhausted, so its outcome is still undetermined; it is taken
            // as a lost claim rather than aborting the task, costing at worst one duplicated
            // execution that a later run heals.
            if( e.statusCode() == 412 || e.statusCode() == 409 )
                return false;
            throw convertAwsException(e, "putObjectIfAbsent", bucket, key);
        } catch (SdkException e) {
            throw convertAwsException(e, "putObjectIfAbsent", bucket, key);
        }
    }

    private PutObjectRequest preparePutObjectRequest(PutObjectRequest.Builder reqBuilder, List<Tag> tags, String contentType, String storageClass) {
        if( cannedAcl != null ) {
            reqBuilder.acl(cannedAcl);
        }
        if( tags != null && !tags.isEmpty()) {
            reqBuilder.tagging(Tagging.builder().tagSet(tags).build());
        }
        if( kmsKeyId != null ) {
            reqBuilder.ssekmsKeyId(kmsKeyId);
        }
        if( storageEncryption!=null ) {
            reqBuilder.serverSideEncryption(storageEncryption);
        }
        if( contentType!=null ) {
            reqBuilder.contentType(contentType);
        }
        if( storageClass!=null ) {
            reqBuilder.storageClass(storageClass);
        }
        return reqBuilder.build();
    }

    /**
     * @see software.amazon.awssdk.services.s3.S3Client#putObject
     */
    public PutObjectResponse putObject(String bucket, String keyName, Path file, List<Tag> tags, String contentType) throws IOException {
        PutObjectRequest req = preparePutObjectRequest(
            PutObjectRequest.builder().bucket(bucket).key(keyName),
            tags, contentType, null);
        if( log.isTraceEnabled() ) {
            log.trace("S3 PutObject request {}", req);
        }
        try {
            return runWithPermit(() -> client.putObject(req, RequestBody.fromFile(file)));
        } catch (SdkException e) {
            throw convertAwsException(e, "putObject", bucket, keyName);
        }
    }

    /**
     * @see software.amazon.awssdk.services.s3.S3Client#putObject
     */
    public PutObjectResponse putObject(String bucket, String keyName, InputStream inputStream, List<Tag> tags, String contentType, long contentLength) throws IOException {
        PutObjectRequest.Builder reqBuilder = PutObjectRequest.builder()
            .bucket(bucket)
            .key(keyName);
        if( cannedAcl != null ) {
            reqBuilder.acl(cannedAcl);
        }
        if( tags != null && !tags.isEmpty()) {
            reqBuilder.tagging(Tagging.builder().tagSet(tags).build());
        }
        if( kmsKeyId != null ) {
            reqBuilder.ssekmsKeyId(kmsKeyId);
        }
        if( storageEncryption!=null ) {
            reqBuilder.serverSideEncryption(storageEncryption);
        }
        if( contentType!=null ) {
            reqBuilder.contentType(contentType);
        }
        PutObjectRequest req = reqBuilder.build();
        if( log.isTraceEnabled() ) {
            log.trace("S3 PutObject request {}", req);
        }
        try {
            return runWithPermit(() -> client.putObject(req, RequestBody.fromInputStream(inputStream, contentLength)));
        } catch (SdkException e) {
            throw convertAwsException(e, "putObject", bucket, keyName);
        }
    }

    /**
     * @see software.amazon.awssdk.services.s3.S3Client#deleteObject
     */
    public void deleteObject(String bucket, String key) throws IOException {
        try {
            runWithPermit(() -> client.deleteObject(DeleteObjectRequest.builder().bucket(bucket).key(key).build()));
        } catch (SdkException e) {
            throw convertAwsException(e, "deleteObject", bucket, key);
        }
    }

    /**
     * @see software.amazon.awssdk.services.s3.S3Client#getBucketAcl
     */
    public AccessControlPolicy getBucketAcl(String bucket) throws IOException {
        try {
            GetBucketAclResponse response = runWithPermit(() -> client.getBucketAcl(GetBucketAclRequest.builder().bucket(bucket).build()));
            return AccessControlPolicy.builder().grants(response.grants()).owner(response.owner()).build();
        } catch (SdkException e) {
            throw convertAwsException(e, "getBucketAcl", bucket, null);
        }
    }

    public void setCannedAcl(String acl) {
        if( acl==null )
            return;
        this.cannedAcl = AwsHelper.parseS3Acl(acl);
        log.debug("Setting S3 canned ACL={} [{}]", this.cannedAcl, acl);
    }

    public void setKmsKeyId(String kmsKeyId) {
        if( kmsKeyId==null )
            return;
        this.kmsKeyId = kmsKeyId;
        log.debug("Setting S3 SSE kms Id={}", kmsKeyId);
    }

    public void setStorageEncryption(String alg) {
        if( alg == null )
            return;
        this.storageEncryption = ServerSideEncryption.fromValue(alg);
        log.debug("Setting S3 SSE storage encryption algorithm={}", alg);
    }

    public void setRequesterPaysEnabled(String requesterPaysEnabled) {
        if( requesterPaysEnabled == null )
            return;
        this.isRequesterPaysEnabled = Boolean.valueOf(requesterPaysEnabled);
        log.debug("Setting S3 requester pays enabled={}", isRequesterPaysEnabled);
    }

    public ObjectCannedACL getCannedAcl() {
        return cannedAcl;
    }

    public software.amazon.awssdk.services.s3.S3Client getClient() {
        return client;
    }

    /**
     * @see software.amazon.awssdk.services.s3.S3Client#getObjectAcl
     */
    public AccessControlPolicy getObjectAcl(String bucketName, String key) throws IOException {
        try {
            GetObjectAclResponse response = runWithPermit(() -> client.getObjectAcl(GetObjectAclRequest.builder().bucket(bucketName).key(key).build()));
            return AccessControlPolicy.builder().grants(response.grants()).owner(response.owner()).build();
        } catch (SdkException e) {
            throw convertAwsException(e, "getObjectAcl", bucketName, key);
        }
    }

    /**
     * @see software.amazon.awssdk.services.s3.S3Client#headObject
     */
    public HeadObjectResponse getObjectMetadata(String bucketName, String key) throws IOException {
        try {
            return runWithPermit(() -> client.headObject(HeadObjectRequest.builder().bucket(bucketName).key(key).build()));
        } catch (SdkException e) {
            throw convertAwsException(e, "getObjectMetadata", bucketName, key);
        }
    }

    /**
     * @see software.amazon.awssdk.services.s3.S3Client#headBucket
     */
    public HeadBucketResponse getBucketMetadata(String bucketName) throws IOException {
        try {
            return runWithPermit(() -> client.headBucket(HeadBucketRequest.builder().bucket(bucketName).build()));
        } catch (SdkException e) {
            throw convertAwsException(e, "getBucketMetadata", bucketName, null);
        }
    }

    public List<Tag> getObjectTags(String bucketName, String key) throws IOException {
        try {
            return runWithPermit(() -> client.getObjectTagging(GetObjectTaggingRequest.builder().bucket(bucketName).key(key).build()).tagSet());
        } catch (SdkException e) {
            throw convertAwsException(e, "getObjectTags", bucketName, key);
        }
    }

    public String getObjectKmsKeyId(String bucketName, String key) throws IOException {
        return getObjectMetadata(bucketName, key).ssekmsKeyId();
    }

    /**
     * @see software.amazon.awssdk.services.s3.S3Client#listObjectsV2Paginator
     */
    public ListObjectsV2Iterable listObjectsV2Paginator(ListObjectsV2Request request) throws IOException {
        // applied here rather than at the call site, as in getObject/getObjectRange:
        // `isRequesterPaysEnabled` is this client's setting, and a caller building a request has no
        // business knowing about it. Without it a requester-pays bucket answers AccessDenied to
        // every listing this client makes.
        if( this.isRequesterPaysEnabled )
            request = request.toBuilder().requestPayer(RequestPayer.REQUESTER).build();
        final ListObjectsV2Request req = request;
        try {
            return runWithPermit(() -> client.listObjectsV2Paginator(req));
        } catch (SdkException e) {
            throw convertAwsException(e, "listObjects", req.bucket(), req.prefix());
        }
    }

    // ===== transfer manager section =====

    synchronized ExtendedS3TransferManager transferManager() {
        if( transferManager == null ) {
            transferPool = ThreadPoolManager.create("S3TransferManager");
            var delegate = S3TransferManager.builder()
                    .s3Client(factory.getS3AsyncClient(S3AsyncClientConfiguration.create(props), global))
                    .executor(transferPool)
                    .build();
            transferManager = new ExtendedS3TransferManager(delegate, props);

        }
        return transferManager;
    }

    public void downloadFile(S3Path source, File target, long size) throws IOException {
        try {
            DownloadFileRequest downloadFileRequest = DownloadFileRequest.builder()
                .getObjectRequest(b -> b.bucket(source.getBucket()).key(source.getKey()))
                .destination(target)
                .build();
            transferManager().downloadFile(downloadFileRequest,size).completionFuture().get();
        } catch (InterruptedException e) {
            Thread.currentThread().interrupt();
            throw new InterruptedIOException(String.format("S3 download file: s3://%s/%s cancelled", source.getBucket(), source.getKey()));
        } catch (ExecutionException e) {
            String msg = String.format("Exception thrown downloading S3 object s3://%s/%s", source.getBucket(), source.getKey());
            throw new IOException(msg, e.getCause());
        }
    }

    private static void createDirectory(Path dir) throws IOException {
        try {
            Files.createDirectory(dir);
        } catch (FileAlreadyExistsException e) {
            log.trace("File already exists: " + dir);
        }
    }

    public void downloadDirectory(S3Path source, File targetFile, SkipDirOption skipDir) throws IOException {
        //
        // the download directory method provided by the TransferManager replicates
        // the source files directory structure in the target path
        // see https://github.com/aws/aws-sdk-java/issues/1321
        //
        // just traverse to source path a copy all files
        //
        final Path target = targetFile.toPath();
        final Queue<OngoingFileDownload> allDownloads = new LinkedList<>();
        final InterruptedIOException[] traversalInterruption = {null};

        FileVisitor<Path> visitor = new SimpleFileVisitor<Path>() {

            public FileVisitResult preVisitDirectory(Path current, BasicFileAttributes attr) throws IOException {
                if( skipDir != null && skipDir.matches(source, current) ) {
                    log.trace("Skip DIR: " + current);
                    return FileVisitResult.SKIP_SUBTREE;
                }
                // get the *delta* path against the source path
                final Path rel = source.relativize(current);
                final String delta = rel != null ? rel.toString() : null;
                final Path newFolder = delta != null ? target.resolve(delta) : target;
                if(log.isTraceEnabled())
                    log.trace("Download DIR: " + current + " -> " + newFolder);
                // this `copy` creates the new folder, but does not copy the contained files
                createDirectory(newFolder);
                return FileVisitResult.CONTINUE;
            }

            @Override
            public FileVisitResult visitFile(Path current, BasicFileAttributes attr) throws IOException {
                // get the *delta* path against the source path
                final Path rel = source.relativize(current);
                final String delta = rel != null ? rel.toString() : null;
                final Path newFile = delta != null ? target.resolve(delta) : target;
                if( log.isTraceEnabled())
                    log.trace("Download file: " + current + " -> "+ FilesEx.toUriString(newFile));
                try {
                    S3Path s3Path = (S3Path)current;
                    DownloadFileRequest downloadFileRequest = DownloadFileRequest.builder()
                        .getObjectRequest(b -> b.bucket(s3Path.getBucket()).key(s3Path.getKey()))
                        .destination(newFile)
                        .build();
                    FileDownload it = transferManager().downloadFile(downloadFileRequest, attr.size());
                    allDownloads.add(new OngoingFileDownload(s3Path.getBucket(), s3Path.getKey(), it));
                } catch (InterruptedException e) {
                    Thread.currentThread().interrupt();
                    // Don't throw immediately - store the exception and continue to clean-up
                    traversalInterruption[0] = new InterruptedIOException(String.format("S3 download directory: s3://%s/%s interrupted", source.getBucket(), source.getKey()));
                    return FileVisitResult.TERMINATE;
                }
                return FileVisitResult.CONTINUE;
            }

            @Override
            public FileVisitResult visitFileFailed(Path current, IOException exc) throws IOException {
                // the attributes of a skipped dir are read before `preVisitDirectory` is invoked,
                // ignore the error when it is removed or cannot be accessed in the meanwhile
                if( skipDir != null && skipDir.matches(source, current) ) {
                    log.trace("Skip DIR: " + current + " - cause: " + exc);
                    return FileVisitResult.CONTINUE;
                }
                throw exc;
            }
        };

        try {
            Files.walkFileTree(source, EnumSet.of(FileVisitOption.FOLLOW_LINKS), Integer.MAX_VALUE, visitor);
        } finally {
            cleanupQueuedDownloads(allDownloads, traversalInterruption[0], source);
        }
    }

    private void cleanupQueuedDownloads(Queue<OngoingFileDownload> allDownloads, InterruptedIOException traversalInterruption, S3Path source) throws IOException {
        try {
            IOException firstException = null;
            while(!allDownloads.isEmpty()) {
                OngoingFileDownload current = allDownloads.poll();
                try {
                    current.download.completionFuture().get();
                } catch (ExecutionException e) {
                    Throwable cause = e.getCause();
                    log.debug("Exception thrown downloading S3 object s3://{}/{}", current.bucket, current.key, cause);
                    if (firstException == null) {
                        firstException = new IOException(String.format("Transfer failed for s3://%s/%s", current.bucket, current.key), cause);
                    } else {
                        firstException.addSuppressed(cause);
                    }
                }
            }

            // Throw traversal interruption first if it occurred
            if (traversalInterruption != null) {
                if (firstException != null) {
                    traversalInterruption.addSuppressed(firstException);
                }
                throw traversalInterruption;
            }

            // Throw download failures if any occurred
            if (firstException != null) {
                throw new IOException(String.format("Some transfers from S3 download directory: s3://%s/%s failed", source.getBucket(), source.getKey()), firstException);
            }
        }
        catch (InterruptedException e) {
            Thread.currentThread().interrupt();
            InterruptedIOException interruptedException = new InterruptedIOException(String.format("Interrupted while download directory s3://%s/%s", source.getBucket(), source.getKey()));
            if (traversalInterruption != null) {
                interruptedException.addSuppressed(traversalInterruption);
            }
            throw interruptedException;
        }
    }

    public void uploadFile(File source, S3Path target) throws IOException {
        var req = PutObjectRequest.builder().bucket(target.getBucket()).key(target.getKey());
        preparePutObjectRequest(req, target.getTagsList(), target.getContentType(), target.getStorageClass());
        var uploadRequest = UploadFileRequest.builder().putObjectRequest(req.build()).source(source).build();
        try {
            transferManager().uploadFile(uploadRequest).completionFuture().get();
        } catch (InterruptedException e) {
            Thread.currentThread().interrupt();
            throw new InterruptedIOException(String.format("S3 upload file: s3://%s/%s interrupted", target.getBucket(), target.getKey()));
        } catch (ExecutionException e) {
            String msg = String.format("Exception thrown uploading S3 object s3://%s/%s", target.getBucket(), target.getKey());
            throw new IOException(msg, e.getCause());
        }
    }

    private Consumer<UploadFileRequest.Builder> transformUploadRequest(List<Tag> tags) {
        return builder -> builder.putObjectRequest(updateBuilder(builder.build().putObjectRequest().toBuilder(), tags).build());
    }

    private PutObjectRequest.Builder updateBuilder(PutObjectRequest.Builder porBuilder, List<Tag> tags) {

        if( cannedAcl != null )
            porBuilder.acl(cannedAcl);
        if( storageEncryption != null )
            porBuilder.serverSideEncryption(storageEncryption);
        if( kmsKeyId != null )
            porBuilder.ssekmsKeyId(kmsKeyId);
        if( tags != null && !tags.isEmpty() )
            porBuilder.tagging(Tagging.builder().tagSet(tags).build());
        return porBuilder;
    }

    /**
     * Upload the content of a local directory to the given S3 path.
     *
     * The {@code followLinks} flag must be set explicitly because the SDK v2 transfer manager
     * defaults to *not* following symbolic links, unlike the SDK v1 {@code TransferManager} which
     * always dereferenced them. Leaving the default in place makes a source directory that is
     * itself a symlink fail as "not a directory", and silently skips symlinked files contained
     * in the uploaded directory. See https://github.com/nextflow-io/nextflow/issues/7509
     */
    public void uploadDirectory(File source, S3Path target, boolean followLinks) throws IOException {
        UploadDirectoryRequest request = UploadDirectoryRequest.builder()
                .bucket(target.getBucket())
                .s3Prefix(target.getKey())
                .source(source.toPath())
                .followSymbolicLinks(followLinks)
                .uploadFileRequestTransformer(transformUploadRequest(target.getTagsList()))
                .build();

        try {
            CompletedDirectoryUpload completed = transferManager().uploadDirectory(request).completionFuture().get();
            if (!completed.failedTransfers().isEmpty()) {
                log.debug("S3 upload directory: s3://{}/{} failed transfers", target.getBucket(), target.getKey());
                throw new IOException("Some transfers in S3 upload directory: s3://"+ target.getBucket() +"/"+ target.getKey() +" has failed - Transfers: " +  completed.failedTransfers() );
            }
        } catch (InterruptedException e) {
            Thread.currentThread().interrupt();
            throw new InterruptedIOException(String.format("S3 upload directory: s3://%s/%s interrupted", target.getBucket(), target.getKey()));
        } catch (ExecutionException e) {
            String msg = String.format("Exception thrown uploading S3 object s3://%s/%s", target.getBucket(), target.getKey());
            throw new IOException(msg, e.getCause());
        }
    }

    /**
     * Apply the given tags to a copy request. Always use the {@code REPLACE} tagging directive so
     * that the destination object gets exactly the requested tag set (empty = no tags) rather than
     * inheriting the source object's tags, which is the S3 {@code COPY} directive default.
     * This prevents transient tags (e.g. Fusion's {@code nextflow.io/temporary=true}) from being
     * propagated to published outputs. See https://github.com/nextflow-io/nextflow/issues/7339
     */
    static void applyTagging(CopyObjectRequest.Builder reqBuilder, List<Tag> tags) {
        reqBuilder.taggingDirective(TaggingDirective.REPLACE);
        if( tags != null && !tags.isEmpty() ) {
            log.debug("Setting tags: {}", tags);
            reqBuilder.tagging(Tagging.builder().tagSet(tags).build());
        }
    }

    public void copyFile(CopyObjectRequest.Builder reqBuilder, List<Tag> tags, String contentType, String storageClass) throws IOException {
        applyTagging(reqBuilder, tags);
        if( cannedAcl != null ) {
            reqBuilder.acl(cannedAcl);
        }
        if( storageEncryption != null ) {
            reqBuilder.serverSideEncryption(storageEncryption);
        }
        if( kmsKeyId !=null ) {
            reqBuilder.ssekmsKeyId(kmsKeyId);
        }
        if( contentType!=null ) {
            reqBuilder.metadataDirective(MetadataDirective.REPLACE);
            reqBuilder.contentType(contentType);
        }
        if( storageClass!=null ) {
            reqBuilder.storageClass(storageClass);
        }
        CopyObjectRequest req = reqBuilder.build();
        if( log.isTraceEnabled() ) {
            log.trace("S3 CopyObject request {}", req);
        }
        CopyRequest copyRequest = CopyRequest.builder().copyObjectRequest(req).build();
        try {
            transferManager().copy(copyRequest).completionFuture().get();
        } catch (InterruptedException e) {
            Thread.currentThread().interrupt();
            throw new InterruptedIOException(String.format("S3 copy s3://%s/%s to s3://%s/%s interrupted", req.sourceBucket(), req.sourceKey(), req.destinationBucket(), req.destinationKey()));
        } catch (ExecutionException e) {
            String msg = String.format("Exception thrown copying S3 object from s3://%s/%s to s3://%s/%s", req.sourceBucket(), req.sourceKey(), req.destinationBucket(), req.destinationKey());
            throw new IOException(msg, e.getCause());
        }

    }

    static class OngoingFileDownload {
        String bucket;
        String key;
        FileDownload download;

        public OngoingFileDownload(String bucket, String key, FileDownload download) {
            this.bucket = bucket;
            this.key = key;
            this.download = download;
        }

    }
}
