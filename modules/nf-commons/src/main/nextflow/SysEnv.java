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

package nextflow;

import java.util.ArrayDeque;
import java.util.Collection;
import java.util.Deque;
import java.util.Map;
import java.util.Set;

/**
 * Helper class that holds a reference system environment and
 * allow to swap to a different one for testing purposes
 *
 * @author Paolo Di Tommaso <paolo.ditommaso@gmail.com>
 */
public class SysEnv {

    private static final Holder holder = new Holder(System.getenv());

    private static final Deque<Map<String,String>> history = new ArrayDeque<>();

    public static boolean containsKey(String key) {
        return holder.containsKey(key);
    }

    public static Map<String,String> get()  {
        return holder;
    }

    public static String get(String name) {
        return holder.get(name);
    }

    public static String get(String name, String defValue) {
        return holder.containsKey(name) ? holder.get(name) : defValue;
    }

    public static boolean getBool(String name, boolean defValue) {
        final String result = get(name,String.valueOf(defValue));
        return Boolean.parseBoolean(result) || "1".equals(result);
    }

    public static Integer getInteger(String name, Integer defValue) {
        final String result = get(name, defValue!=null ? String.valueOf(defValue) : null);
        return result!=null ? Integer.valueOf(result) : null;
    }

    public static Long getLong(String name, Long defValue) {
        final String result = get(name, defValue!=null ? String.valueOf(defValue) : null);
        return result!=null ? Long.valueOf(result) : null;
    }

    /**
     * Check if agent output mode is enabled via environment variables.
     * When enabled, Nextflow replaces interactive ANSI logging with minimal,
     * structured output optimized for AI agents.
     *
     * The mode is auto-detected from a truthy {@code AGENT} or {@code CLAUDECODE}.
     * {@code NXF_AGENT_MODE} overrides the detection in either direction: when set,
     * its boolean value decides and the other variables are ignored.
     *
     * @return {@code true} if agent mode is enabled
     */
    public static boolean isAgentMode() {
        if( get("NXF_AGENT_MODE") != null )
            return getBool("NXF_AGENT_MODE", false);
        return getBool("AGENT", false) ||
               getBool("CLAUDECODE", false);
    }

    public static void push(Map<String,String> env) {
        history.push(holder.getTarget());
        holder.setTarget(env);
    }

    public static void pop() {
        holder.setTarget(history.pop());
    }

    /**
     * Map view of the current environment, which can be swapped for testing purposes.
     */
    private static final class Holder implements Map<String,String> {
        private Map<String,String> target;
        Holder(Map<String,String> target) { this.target = target; }
        Map<String,String> getTarget() { return target; }
        void setTarget(Map<String,String> target) { this.target = target; }

        @Override public int size() { return target.size(); }
        @Override public boolean isEmpty() { return target.isEmpty(); }
        @Override public boolean containsKey(Object key) { return target.containsKey(key); }
        @Override public boolean containsValue(Object value) { return target.containsValue(value); }
        // Groovy maps may hold GString values, which the Groovy implementation coerced to String
        @Override public String get(Object key) { return str(((Map<?,?>) target).get(key)); }
        @Override public String put(String key, String value) { return target.put(key, value); }
        @Override public String remove(Object key) { return target.remove(key); }
        @Override public void putAll(Map<? extends String, ? extends String> m) { target.putAll(m); }
        @Override public void clear() { target.clear(); }
        @Override public Set<String> keySet() { return target.keySet(); }
        @Override public Collection<String> values() { return target.values(); }
        @Override public Set<Entry<String,String>> entrySet() { return target.entrySet(); }
        @Override public String getOrDefault(Object key, String defaultValue) { return target.containsKey(key) ? get(key) : defaultValue; }

        private static String str(Object value) { return value != null ? value.toString() : null; }
    }
}
