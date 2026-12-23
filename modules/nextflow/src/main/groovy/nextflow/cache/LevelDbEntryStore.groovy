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
import org.iq80.leveldb.DB
import org.iq80.leveldb.Options
import org.iq80.leveldb.impl.Iq80DBFactory

/**
 * Entries in the LevelDB format used by earlier versions
 */
@CompileStatic
class LevelDbEntryStore implements EntryStore {

    private final DB db

    LevelDbEntryStore(Path dir) {
        this.db = Iq80DBFactory.@factory.open(dir.toFile(), new Options().createIfMissing(true))
    }

    @Override
    byte[] get(byte[] key) {
        return db.get(key)
    }

    @Override
    void put(byte[] key, byte[] value) {
        db.put(key, value)
    }

    @Override
    void delete(byte[] key) {
        db.delete(key)
    }

    /** Return the number of entries copied */
    int copyTo(EntryStore target) {
        int count = 0
        try( final entries = db.iterator() ) {
            entries.seekToFirst()
            while( entries.hasNext() ) {
                final entry = entries.next()
                target.put(entry.key, entry.value)
                count++
            }
        }
        return count
    }

    @Override
    void close() {
        db.close()
    }
}
