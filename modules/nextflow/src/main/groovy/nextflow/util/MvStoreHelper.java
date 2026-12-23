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

package nextflow.util;

import java.io.IOException;
import java.io.RandomAccessFile;
import java.nio.ByteBuffer;
import java.nio.channels.FileChannel;
import java.nio.channels.FileLock;
import java.nio.file.Path;

import org.h2.mvstore.MVMap;
import org.h2.mvstore.MVStore;
import org.h2.mvstore.type.ByteArrayDataType;
import org.h2.mvstore.type.LongDataType;
import org.h2.store.fs.FileBaseDefault;
import org.h2.store.fs.FilePath;
import org.h2.store.fs.FilePathWrapper;
import org.slf4j.Logger;
import org.slf4j.LoggerFactory;

/**
 * Opens H2 MVStore files that stay usable when a thread is interrupted
 */
public class MvStoreHelper {

    private static final Logger log = LoggerFactory.getLogger(MvStoreHelper.class);

    private static final String SCHEME = "nxf-raf";

    static {
        FilePath.register(new RafFilePath());
    }

    public static MVStore.Builder builder(Path file) {
        return new MVStore.Builder().fileName(SCHEME + ":" + file.toAbsolutePath());
    }

    /** Open a map for temporary data. Close it with {@link #closeTempMap} */
    public static MVMap<Long, byte[]> openTempMap(Path file) {
        final MVStore store = builder(file).open();
        // old versions are never read
        store.setVersionsToKeep(0);
        return store.openMap("entries", new MVMap.Builder<Long, byte[]>()
                .keyType(LongDataType.INSTANCE)
                .valueType(ByteArrayDataType.INSTANCE));
    }

    /** Close a temporary map. The last entries are lost unless {@code keep} is true */
    public static void closeTempMap(MVMap<Long, byte[]> map, boolean keep) {
        if( map == null )
            return;
        try {
            if( keep )
                map.getStore().commit();
        }
        catch( Exception e ) {
            log.warn("Unable to save temporary file: {}", map.getStore().getFileStore(), e);
        }
        finally {
            map.getStore().closeImmediately();
        }
    }

    /** Unlike a {@link FileChannel}, a {@link RandomAccessFile} is not closed by an interrupt */
    // public because H2 creates it by reflection
    public static class RafFilePath extends FilePathWrapper {
        @Override
        public String getScheme() {
            return SCHEME;
        }

        @Override
        public FileChannel open(String mode) throws IOException {
            return new RafChannel(new RandomAccessFile(getBase().toString(), mode));
        }
    }

    /** Synchronized because all the calls share the position of the file */
    private static class RafChannel extends FileBaseDefault {
        private final RandomAccessFile file;

        RafChannel(RandomAccessFile file) {
            this.file = file;
        }

        @Override
        public synchronized int read(ByteBuffer dst, long position) throws IOException {
            final byte[] data = new byte[dst.remaining()];
            file.seek(position);
            final int len = file.read(data);
            if( len > 0 )
                dst.put(data, 0, len);
            return len;
        }

        @Override
        public synchronized int write(ByteBuffer src, long position) throws IOException {
            final byte[] data = new byte[src.remaining()];
            src.get(data);
            file.seek(position);
            file.write(data);
            return data.length;
        }

        @Override
        public long size() throws IOException {
            return file.length();
        }

        @Override
        protected synchronized void implTruncate(long size) throws IOException {
            file.setLength(size);
        }

        @Override
        public void force(boolean metaData) throws IOException {
            file.getFD().sync();
        }

        @Override
        public FileLock tryLock(long position, long size, boolean shared) throws IOException {
            return file.getChannel().tryLock(position, size, shared);
        }

        @Override
        protected void implCloseChannel() throws IOException {
            file.close();
        }
    }
}
