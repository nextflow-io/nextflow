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

package nextflow.cache

import java.nio.channels.FileLock
import java.nio.file.Files
import java.nio.file.Path
import java.nio.file.StandardCopyOption
import java.util.concurrent.ConcurrentHashMap

import com.google.common.hash.HashCode
import groovy.transform.CompileStatic
import groovy.util.logging.Slf4j
import nextflow.Const
import nextflow.SysEnv
import nextflow.exception.AbortOperationException
import nextflow.util.CacheHelper
/**
 * Implement the default nextflow cache store that save the cache data
 * into the local directory using an embedded H2 MVStore, or LevelDB
 * for the caches written by earlier versions or when NXF_LEGACY_CACHE is set
 *
 * @author Paolo Di Tommaso <paolo.ditommaso@gmail.com>
 */
@Slf4j
@CompileStatic
class DefaultCacheStore implements CacheStore {

    /** The task entries */
    private EntryStore db

    /** Holds the session lock until it is closed */
    private RandomAccessFile lockHandle

    /** Sessions open in this process. Closing a second handle of a lock file would release the lock */
    private static final Set<Path> OPEN_SESSIONS = ConcurrentHashMap.newKeySet()

    /** Set only when this store added its session to OPEN_SESSIONS */
    private Path openSession

    /** The session UUID */
    private UUID uniqueId

    /** The unique run name associated to this cache instance */
    private String runName

    /** The base folder against which the cache is located. Default: current working directory  */
    private Path baseDir

    /** The actual path where DB and index file are located */
    private Path dataDir

    /** The MVStore file */
    private Path mvFile

    /** The LevelDB folder */
    private Path levelDbDir

    private final int KEY_SIZE

    /** The path to the index file */
    private Path indexFile

    /** Index file read/write handle */
    private RandomAccessFile indexHandle


    DefaultCacheStore(UUID uniqueId, String runName, Path home=null) {
        this.KEY_SIZE = CacheHelper.hasher('x').hash().asBytes().size()
        this.uniqueId = uniqueId
        this.runName = runName
        this.baseDir = home ?: Const.appCacheDir.toAbsolutePath()
        this.dataDir = baseDir.resolve("cache/$uniqueId")
        this.mvFile = dataDir.resolve('db.mv')
        this.levelDbDir = dataDir.resolve('db')
        this.indexFile = dataDir.resolve("index.$runName")
    }

    private void openDb(boolean newRun) {
        try {
            acquireLock()
            db = newRun ? openForRun() : openExisting()
            if( newRun )
                indexFile.delete()
            indexHandle = new RandomAccessFile(indexFile.toFile(), newRun ? 'rw' : 'r')
        }
        catch( Throwable e ) {
            close()
            throw e
        }
    }

    /** Needed because MVStore releases its own lock during compaction */
    private void acquireLock() {
        final file = dataDir.resolve('db.lock').toFile()
        final session = dataDir.toRealPath()
        if( !OPEN_SESSIONS.add(session) )
            throw lockError(file)
        openSession = session
        FileLock lock
        try {
            lockHandle = new RandomAccessFile(file, 'rw')
            lock = lockHandle.channel.tryLock()
        }
        catch( IOException e ) {
            throw openError(file, e)
        }
        if( !lock )
            throw lockError(file)
    }

    private EntryStore openForRun() {
        if( !mvFile.exists() ) {
            if( SysEnv.getBool('NXF_LEGACY_CACHE', false) )
                return openLevelDb()
            if( hasLevelDb() )
                migrate()
        }
        return openMvStore(true)
    }

    private EntryStore openExisting() {
        if( mvFile.exists() )
            return openMvStore(false)
        if( hasLevelDb() )
            return openLevelDb()
        throw new AbortOperationException("Missing cache DB: $dataDir")
    }

    private boolean hasLevelDb() {
        return levelDbDir.resolve('CURRENT').exists()
    }

    private EntryStore openMvStore(boolean compactOnClose) {
        try {
            return new MvStoreEntryStore(mvFile, compactOnClose)
        }
        catch( Exception e ) {
            // no advice about file locks, because db.lock on the same file system was locked
            final msg = """\
                Can't open cache DB: $mvFile

                Cause: ${e.message}

                If the file is damaged, delete it and resume. The tasks saved only in it will run again.""".stripIndent()
            throw new IOException(msg, e)
        }
    }

    private LevelDbEntryStore openLevelDb() {
        final file = levelDbDir.toFile()
        try {
            return new LevelDbEntryStore(levelDbDir)
        }
        catch( Exception e ) {
            // earlier versions take this lock, not db.lock
            throw e.message?.startsWith('Unable to acquire lock') ? lockError(new File(file, 'LOCK')) : openError(file, e)
        }
    }

    /** Copy the LevelDB entries to MVStore. The LevelDB files are kept for earlier versions */
    private void migrate() {
        log.info "Migrating the task cache of session $uniqueId to a new format"
        final temp = dataDir.resolve('db.mv.migrating')
        final source = openLevelDb()
        try {
            Files.deleteIfExists(temp)
            int count
            try( final target = new MvStoreEntryStore(temp, false) ) {
                count = source.copyTo(target)
                target.flush()
            }
            // read it again, because H2 can miss a write error when the thread is interrupted
            try( final target = new MvStoreEntryStore(temp, false) ) {
                if( target.size() != count )
                    throw new IOException("Copied ${target.size()} of $count entries")
            }
            Files.move(temp, mvFile, StandardCopyOption.ATOMIC_MOVE)
        }
        catch( Exception e ) {
            temp.toFile().delete()
            final msg = """\
                Can't migrate cache DB: $levelDbDir

                Cause: ${e.message}

                The existing cache was not changed. To resume with it, set the environment
                variable NXF_LEGACY_CACHE=true.""".stripIndent()
            throw new IOException(msg, e)
        }
        finally {
            source.closeQuietly()
        }
    }

    private IOException lockError(File file) {
        final msg = """\
            Unable to acquire lock on session with ID $uniqueId

            Common reasons for this error are:
             - You are trying to resume the execution of an already running pipeline
             - A previous execution was abruptly interrupted, leaving the session open

            You can see which process is holding the lock file by using the following command:
             - lsof $file""".stripIndent()
        return new IOException(msg)
    }

    private static IOException openError(File file, Exception cause) {
        final msg = """\
            Can't open cache DB: $file

            Cause: ${cause.message}

            This can happen when the cache DB is located on a file system that does not
            support file locks, which is common for network file systems (NFS, Lustre, GPFS, …).
            In that case you can either:
              1. Set the NXF_CACHE_DIR environment variable to a lock-capable path.
              2. Run Nextflow from a local directory and point the work directory to your
                 shared file system using the `-w` command line option.""".stripIndent()
        return new IOException(msg, cause)
    }

    @Override
    DefaultCacheStore open() {
        dataDir.mkdirs()
        openDb(true)
        return this
    }

    @Override
    DefaultCacheStore openForRead() {
        if( !indexFile.exists() )
            throw new AbortOperationException("Missing cache index file: $indexFile")
        openDb(false)
        return this
    }

    @Override
    void drop() {
        close()
        dataDir.deleteDir()
    }

    @Override
    void close() {
        try {
            indexHandle.closeQuietly()
            db.closeQuietly()
        }
        finally {
            lockHandle.closeQuietly()
            if( openSession )
                OPEN_SESSIONS.remove(openSession)
            openSession = null
        }
    }

    @Override
    void writeIndex(HashCode key, boolean cached) {
        indexHandle.write(key.asBytes())
        indexHandle.writeBoolean(cached)
    }

    @Override
    void deleteIndex() {
        indexFile.delete()
    }

    @Override
    Iterator<Index> iterateIndex() {
        return new Iterator<Index>() {
            private Index next

            {
                next = fetch()
            }

            @Override
            boolean hasNext() {
                return next != null
            }

            @Override
            Index next() {
                final result = next
                next = fetch()
                return result
            }

            private Index fetch() {
                byte[] key = new byte[KEY_SIZE]
                if( indexHandle.read(key) == -1 )
                    return null
                final cached = indexHandle.readBoolean()
                return new Index (HashCode.fromBytes(key), cached)
            }
        }
    }

    @Override
    byte[] getEntry(HashCode key) {
        return db.get(key.asBytes())
    }

    @Override
    void putEntry(HashCode key, byte[] value) {
        db.put(key.asBytes(), value)
    }

    @Override
    void deleteEntry(HashCode key) {
        db.delete(key.asBytes())
    }
}
