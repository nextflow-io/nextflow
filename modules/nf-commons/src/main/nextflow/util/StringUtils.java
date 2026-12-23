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

import java.util.Arrays;
import java.util.Collections;
import java.util.HashMap;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.regex.Matcher;
import java.util.regex.Pattern;

import com.google.common.net.InetAddresses;
import org.codehaus.groovy.runtime.typehandling.DefaultTypeTransformation;

/**
 * String helper routines
 *
 * @author Paolo Di Tommaso <paolo.ditommaso@gmail.com>
 */
public class StringUtils {

    public static final Pattern URL_PROTOCOL = Pattern.compile("^([a-zA-Z0-9]*):\\/\\/(.+)");
    private static final Pattern URL_USER_INFO = Pattern.compile("(?<=[a-zA-Z0-9]://)[^/\\s'\"]+(?=@)");
    private static final Pattern URL_PASSWORD = Pattern.compile("^[a-zA-Z][a-zA-Z0-9]*:\\/\\/(.+)@.+");

    /**
     * Deprecated. Use {@link nextflow.file.FileHelper#getUrlProtocol(java.lang.String)} instead
     */
    @Deprecated
    public static String getUrlProtocol(String str) {
        final Matcher m = URL_PROTOCOL.matcher(str);
        return m.matches() ? m.group(1) : null;
    }

    private static final Pattern BASE_URL = Pattern.compile("(?i)((?:[a-z][a-zA-Z0-9]*)?://[^:|/]+(?::\\d*)?)(?:$|/.*)");

    /**
     * Deprecated. Use {@link nextflow.file.FileHelper#baseUrl(java.lang.String)} instead
     */
    @Deprecated
    public static String baseUrl(String url) {
        if( url == null || url.isEmpty() )
            return null;
        final Matcher m = BASE_URL.matcher(url);
        return m.matches() ? m.group(1).toLowerCase() : null;
    }

    // the `name:` or `name=` of a pair; the name starts only at the beginning of a `[\w-]` run and
    // possessive quantifiers never backtrack, so scanning stays linear on long inputs
    private static final Pattern KEY_SEP = Pattern.compile("(?<![\\w-])([\\w-]++)[\"']?\\s*+[:=]\\s*+");

    // the value of a sensitive pair; an unquoted value ends at a quote, a space, `]` or `, `
    // (the entry separator of a map rendered as text)
    private static final Pattern VALUE = Pattern.compile("(?i:bearer|basic)[ \\t]++(?:[^\\s\"',\\]]|,(?!\\s))++|\"[^\"]*+\"|'[^']*+'|[\"']?(?:[^\\s\"',\\]]|,(?!\\s))++");

    // stricter than isSensitiveName: in free text any word followed by `:` or `=` is a candidate
    private static final Pattern SENSITIVE_WORD = Pattern.compile("(?i)auth\\d*$|authorization|token|password|passwd|secret|license|credential|(?:_key|accountkey|accesskey|apikey|privatekey)$");

    private static boolean isSensitiveWord(String word) {
        return !word.equalsIgnoreCase("tokens") && SENSITIVE_WORD.matcher(word).find();
    }

    // lower case parts of names that may hold a credential; `apikey` covers LLM provider keys, e.g. OPENAI_API_KEY
    public static final List<String> SENSITIVE_NAME_PARTS = Collections.unmodifiableList(Arrays.asList("password","passwd","token","secret","license","auth","credential",
        "apikey","api_key","accesskey","access_key","privatekey","private_key","accountkey","account_key"));

    /**
     * @return {@code true} when a config option or environment variable name may hold a credential
     */
    public static boolean isSensitiveName(String name) {
        if( name == null || name.isEmpty() )
            return false;
        final String str = name.toLowerCase();
        if( (str.length()>3 && str.startsWith("aws")) || str.endsWith("_key") )
            return true;
        for( String it : SENSITIVE_NAME_PARTS ) {
            if( str.contains(it) )
                return true;
        }
        return false;
    }

    public static String stripSecrets(String message) {
        if( message == null )
            return message;
        // the value is read only for a sensitive name, so a non-sensitive value never hides a pair that follows it
        final StringBuilder result = new StringBuilder();
        final Matcher key = KEY_SEP.matcher(message).useTransparentBounds(true);
        final Matcher value = VALUE.matcher(message);
        int last = 0;
        while( key.find() ) {
            if( !isSensitiveWord(key.group(1).replace('-','_')) )
                continue;
            value.region(key.end(), message.length());
            if( !value.lookingAt() )
                continue;
            final String str = value.group();
            final String open = str.startsWith("\"") || str.startsWith("'") ? str.substring(0,1) : "";
            final String close = !open.isEmpty() && str.length()>1 && str.endsWith(open) ? open : "";
            result.append(message, last, key.end()).append(open).append("********").append(close);
            last = value.end();
            key.region(last, message.length());
        }
        return result.append(message, last, message.length()).toString();
    }

    @SuppressWarnings({"rawtypes", "unchecked"})
    public static Map stripSecrets(Map map) {
        if( map==null )
            return null;
        final Map copy = new HashMap(map.size());
        for( Object it : map.entrySet() ) {
            final Map.Entry entry = (Map.Entry) it;
            if( entry.getValue() instanceof Map ) {
                copy.put( entry.getKey(), stripSecrets((Map)entry.getValue()));
            }
            else if( isSensitiveName(entry.getKey() != null ? entry.getKey().toString() : null) )  {
                copy.put(entry.getKey(), asBoolean(entry.getValue()) ? "****" : redact(entry.getValue()));
            }
            else {
                copy.put(entry.getKey(), redactUrlPassword(entry.getValue()));
            }
        }
        return copy;
    }

    public static String redact(Object value) {
        if( value==null )
            return "(null)";
        if( !asBoolean(value) )
            return "(empty)";
        final String str = value.toString();
        return str.length()>=10 ? str.substring(0,3) + "****" : "****";
    }

    public static String redactUrlPassword(Object value) {
        final String str = String.valueOf(value);
        final Matcher m = URL_PASSWORD.matcher(str);
        if( m.matches() ) {
            // mask it all: a prefix can show the password after a short user name, and the user name can be a token
            return replaceGroup(m, str, 1, "****");
        }
        return str;
    }

    /**
     * Mask all the values of a map, whatever their name. Use it for environment variables, which
     * can hold a credential under any name; use {@link #stripSecrets(Map)} to mask by name instead
     */
    public static Map<String,String> redactValues(Map<String,?> map) {
        if( map == null )
            return null;
        final Map<String,String> result = new LinkedHashMap<>();
        for( Map.Entry<String,?> it : map.entrySet() )
            result.put(it.getKey(), redact(it.getValue()));
        return result;
    }

    /**
     * Mask the user info of any url in a text e.g. {@code https://user:token@host/path}
     */
    public static String redactUserInfo(String text) {
        return text != null ? URL_USER_INFO.matcher(text).replaceAll("****") : null;
    }

    // Groovy truth of an arbitrary value; strings are checked without the Groovy runtime
    private static boolean asBoolean(Object value) {
        if( value instanceof CharSequence str )
            return !str.isEmpty();
        return DefaultTypeTransformation.castToBoolean(value);
    }

    public static String replaceGroup(Matcher matcher, String source, int groupToReplace, String replacement) {
        return new StringBuilder(source)
                .replace(matcher.start(groupToReplace), matcher.end(groupToReplace), replacement)
                .toString();
    }

    public static boolean isIpV6String(String address) {
        if( address == null || address.isEmpty() || !address.contains(":") )
            return false;
        try {
            return InetAddresses.forString(address).getAddress().length==16;
        }
        catch (IllegalArgumentException e) {
            return false;
        }
    }

    public static String formatHostName(String host, String port) {
        if( port == null || port.isEmpty() || host == null || host.isEmpty() )
            return host;
        final boolean ipv6 = isIpV6String(host);
        return ipv6 ? "[" + host + "]:" + port : host + ":" + port;
    }
}
