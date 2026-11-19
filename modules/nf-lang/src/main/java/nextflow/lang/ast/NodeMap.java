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
package nextflow.lang.ast;

import java.util.Arrays;

/**
 * A side table from the nodes of one file to values, backed by an array
 * indexed by node id.
 *
 * @author Ben Sherman <bentshermann@gmail.com>
 */
public final class NodeMap<V> {

    private Object[] values;

    public NodeMap(int nodeCount) {
        values = new Object[nodeCount];
    }

    @SuppressWarnings("unchecked")
    public V get(Node node) {
        var id = node.id();
        return id < values.length ? (V) values[id] : null;
    }

    public void put(Node node, V value) {
        var id = node.id();
        if (id >= values.length)
            values = Arrays.copyOf(values, Math.max(id + 1, values.length * 2));
        values[id] = value;
    }
}
