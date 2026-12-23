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

package nextflow.sort;

import java.io.IOException;

import nextflow.util.KryoHelper;
import nextflow.util.MvStoreHelper;
import org.h2.mvstore.MVMap;

/**
 * Big sort that keeps the entries in a temporary H2 MVStore file
 *
 * @author Paolo Di Tommaso <paolo.ditommaso@gmail.com>
 */
public class MvStoreSort<V> extends BigSort<V> {

    private MVMap<Long, byte[]> db;

    /**
     * Creates a DB instance
     * @return The {@code MvStoreSort} object itself
     * @throws IOException
     */
    public MvStoreSort<V> create() throws IOException {
        super.create();
        db = MvStoreHelper.openTempMap(getTempDir().resolve("data.mv"));
        return this;
    }

    /**
     * Put a value into the DB
     *
     * @param key   The entry key
     * @param value The entry value
     * @return The length in bytes of the object inserted (including the key)
     */
    @Override
    protected int put(long key, V value) {
        byte[] dbValue = KryoHelper.serialize(value);
        db.put(key, dbValue);
        return 8 + dbValue.length;
    }

    /**
     * Retrieve an object from the DB
     * @param key The entry key
     * @return The object instance
     */
    @Override
    @SuppressWarnings("unchecked")
    protected V get(long key) {
        return (V)KryoHelper.deserialize(db.get(key));
    }

    /**
     * Shutdown the DB and remove temporary files
     */
    public void close() {
        if( db != null ) {
            if( !getDeleteTempFilesOnClose() )
                db.getStore().commit();
            db.getStore().closeImmediately();
        }
        super.close();
    }
}
