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

package nextflow.plugin;

import java.io.IOException;
import java.io.InputStream;
import java.nio.charset.Charset;
import java.util.ArrayList;
import java.util.Collections;
import java.util.HashMap;
import java.util.List;
import java.util.Map;

/**
 * Model the collection of default plugins used if no plugins are provided by the user
 *
 * @author Paolo Di Tommaso <paolo.ditommaso@gmail.com>
 */
public class DefaultPlugins {

    public static final DefaultPlugins INSTANCE = new DefaultPlugins();

    static final String CORE_NAMESPACE = "nextflow-io";

    private Map<String,PluginRef> plugins = new HashMap<>(20);

    protected DefaultPlugins() {
        plugins = parseMeta(readMeta());
    }

    private String readMeta() {
        try( InputStream stream = getClass().getResourceAsStream("/META-INF/plugins-info.txt") ) {
            return stream != null ? new String(stream.readAllBytes(), Charset.defaultCharset()) : null;
        }
        catch( IOException e ) {
            throw new RuntimeException(e);
        }
    }

    protected Map<String,PluginRef> parseMeta(String meta) {
        if( meta == null || meta.isEmpty() )
            return Collections.emptyMap();

        final Map<String,PluginRef> result = new HashMap<>(20);
        for( String line : meta.lines().toList() ) {
            final PluginRef spec = PluginRef.parse(line);
            result.put(spec.getId(), spec);
        }
        return result;
    }

    public PluginRef getPlugin(String pluginId) throws IllegalArgumentException {
        if( pluginId == null || pluginId.isEmpty() )
            throw new IllegalArgumentException("Missing pluginId argument");
        final PluginRef result = find(pluginId);
        if( result == null )
            throw new IllegalArgumentException("Unknown Nextflow plugin '" + pluginId + "'");
        return result;
    }

    public boolean hasPlugin(String pluginId) {
        return find(pluginId) != null;
    }

    // a moved core plugin is known by its plain name and its `nextflow-io` ID
    private PluginRef find(String pluginId) {
        final PluginRef result = plugins.get(pluginId);
        if( result != null || pluginId == null || pluginId.isEmpty() )
            return result;
        if( !pluginId.contains("/") )
            return plugins.get(CORE_NAMESPACE + "/" + pluginId);
        if( !pluginId.startsWith(CORE_NAMESPACE + "/") )
            return null;
        final PluginRef plain = plugins.get(PluginRef.name(pluginId));
        return plain != null ? new PluginRef(pluginId, plain.getVersion()) : null;
    }

    public List<PluginRef> getPlugins() {
        return new ArrayList<>(plugins.values());
    }

    public String toSortedString() {
        return toSortedString(",");
    }

    public String toSortedString(String divisor) {
        final List<PluginRef> result = getPlugins();
        Collections.sort(result);
        final List<String> items = new ArrayList<>(result.size());
        for( PluginRef it : result )
            items.add(String.valueOf(it));
        return String.join(divisor, items);
    }

    @Override
    public String toString() {
        return "DefaultPlugins" + getPlugins();
    }
}
