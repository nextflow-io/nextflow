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

import java.nio.file.Path

import groovy.transform.CompileStatic
import groovy.util.logging.Slf4j
import nextflow.util.MvStoreHelper
import org.h2.mvstore.MVMap
import org.h2.mvstore.MVStore
import org.h2.mvstore.type.ByteArrayDataType

/**
 * Entries in an H2 MVStore file
 */
@Slf4j
@CompileStatic
class MvStoreEntryStore implements EntryStore {

    private final Path file

    private final boolean compactOnClose

    private final MVStore store

    private final MVMap<byte[], byte[]> entries

    MvStoreEntryStore(Path file, boolean compactOnClose) {
        this.file = file
        this.compactOnClose = compactOnClose
        // smaller pages rewrite fewer bytes for each changed entry (default 16 KB)
        this.store = MvStoreHelper.builder(file).pageSplitSize(2048).open()
        this.entries = store.openMap('entries', new MVMap.Builder<byte[], byte[]>()
            .keyType(ByteArrayDataType.INSTANCE)
            .valueType(ByteArrayDataType.INSTANCE))
    }

    @Override
    byte[] get(byte[] key) {
        return entries.get(key)
    }

    @Override
    void put(byte[] key, byte[] value) {
        entries.put(key, value)
    }

    @Override
    void delete(byte[] key) {
        entries.remove(key)
    }

    /** Save all the entries to the disk, or fail */
    void flush() {
        store.commit()
        store.sync()
    }

    @Override
    void close() {
        if( store.isClosed() )
            return
        try {
            // MVStore.close() never returns if its own commit fails
            store.commit()
            store.close(compactOnClose ? -1 : 0)
        }
        catch( Exception e ) {
            log.warn("Unable to close cache DB: $file -- ${e.message}", e)
            store.closeImmediately()
            // left by a failed compaction
            new File("${file}.tempFile").delete()
        }
    }
}
