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

package nextflow.cloud.aws.nio.util;

import java.util.function.Function;

import software.amazon.awssdk.services.s3.DelegatingS3Client;
import software.amazon.awssdk.services.s3.S3Client;
import software.amazon.awssdk.services.s3.model.S3Request;

/**
 * S3 client that runs every operation with the plugin classloader as the
 * thread context classloader.
 *
 * The SDK parses XML responses with an {@code XMLInputFactory} cached in a
 * {@code ThreadLocal} and created by {@code XMLInputFactory.newInstance()},
 * which discovers providers through the context classloader. Nextflow threads
 * use the application classloader, which can't see the plugin's Woodstox
 * dependency, so the JDK factory would be used instead. The JDK factory retains
 * the last parsed document, which exhausts the heap when many virtual threads
 * call S3 concurrently (see #4995).
 */
public class PluginClassLoaderS3Client extends DelegatingS3Client {

    private static final ClassLoader PLUGIN_CLASS_LOADER = PluginClassLoaderS3Client.class.getClassLoader();

    public PluginClassLoaderS3Client(S3Client delegate) {
        super(delegate);
    }

    @Override
    protected <T extends S3Request, ReturnT> ReturnT invokeOperation(T request, Function<T, ReturnT> operation) {
        final Thread thread = Thread.currentThread();
        final ClassLoader previous = thread.getContextClassLoader();
        thread.setContextClassLoader(PLUGIN_CLASS_LOADER);
        try {
            return operation.apply(request);
        }
        finally {
            thread.setContextClassLoader(previous);
        }
    }
}
