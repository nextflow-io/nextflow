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

import java.nio.file.Files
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
        final isNew = !Files.exists(file) || Files.size(file)==0
        // smaller pages rewrite fewer bytes for each changed entry (default 16 KB)
        this.store = MvStoreHelper.builder(file).pageSplitSize(2048).open()
        // H2 opens a truncated file as an empty store
        if( !isNew && !store.hasMap('entries') ) {
            store.closeImmediately()
            throw new IOException("The file is damaged. Delete it to continue without its entries")
        }
        this.entries = store.openMap('entries', new MVMap.Builder<byte[], byte[]>()
            .keyType(ByteArrayDataType.INSTANCE)
            .valueType(ByteArrayDataType.INSTANCE))
        // save the empty map, so that a killed run does not look like a damaged file
        if( isNew )
            store.commit()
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

    int size() {
        return entries.size()
    }

    /** Save all the entries to the disk */
    void flush() {
        store.commit()
        store.sync()
    }

    @Override
    void close() {
        if( store.isClosed() )
            return
        // on an interrupted thread, H2 does not report a failed commit
        final interrupted = Thread.interrupted()
        try {
            if( save() )
                closeFile()
        }
        finally {
            if( interrupted )
                Thread.currentThread().interrupt()
        }
    }

    /** Needed because MVStore.close() never returns if its own commit fails */
    private boolean save() {
        try {
            store.commit()
            return true
        }
        catch( Exception e ) {
            log.warn("Unable to save cache DB: $file -- ${e.message}", e)
            store.closeImmediately()
            return false
        }
    }

    private void closeFile() {
        try {
            store.close(compactOnClose ? -1 : 0)
        }
        catch( Exception e ) {
            log.warn("Unable to compact cache DB: $file -- No entries were lost -- ${e.message}", e)
            store.closeImmediately()
            new File("${file}.tempFile").delete()
        }
    }
}
