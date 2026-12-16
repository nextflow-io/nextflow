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

import java.io.File;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;

import groovy.lang.GString;
import nextflow.extension.FilesEx;

/**
 * Escape helper class
 *
 * @author Paolo Di Tommaso <paolo.ditommaso@gmail.com>
 */
public class Escape {

    private static final List<String> SPECIAL_CHARS = List.of("'", "\"", " ", "(", ")", "\\", "!", "&", "|", "<", ">", "`", ":", ";");

    private static final List<String> VAR_CHARS = List.of("$");

    // a task data file name is literal, so `$` is escaped too
    private static final List<String> DATA_PATH_CHARS = concat(SPECIAL_CHARS, "$");

    private static final List<String> WILDCARDS = List.of("*", "?", "{", "}", "[", "]", "'", "\"", " ", "(", ")", "\\", "!", "&", "|", "<", ">", "`", ":");

    private static List<String> concat(List<String> list, String item) {
        final List<String> result = new ArrayList<>(list);
        result.add(item);
        return List.copyOf(result);
    }

    private static String replace(List<String> special, String str) {
        return replace(special, str, false);
    }

    private static String replace(List<String> special, String str, boolean doNotEscapeComplement) {
        final StringBuilder copy = new StringBuilder(str.length() +10);
        for( int i=0; i<str.length(); i++) {
            final char ch = str.charAt(i);
            final int p = special.indexOf(String.valueOf(ch));
            if( p != -1 ) {
                // when ! is the first character after a `[` it should not be escaped
                // see http://man7.org/linux/man-pages/man7/glob.7.html
                final boolean isComplement = doNotEscapeComplement && ch=='!' && ( i>0 && str.charAt(i-1)=='[' && (i==1 || str.charAt(i-2)!='\\') && str.substring(i).contains("]"));
                if( !isComplement )
                    copy.append('\\');
            }
            copy.append(ch);
        }
        return copy.toString();
    }

    public static String wildcards(String str) {
        return replace(WILDCARDS, str);
    }

    public static String path(String val) {
        return replace(SPECIAL_CHARS, val, true);
    }

    public static String path(Path val) {
        return path(val.toString());
    }

    /**
     * Escape a path that comes from the task data, e.g. an input file name, so that it is used literally
     */
    public static String dataPath(String val) {
        checkNewline(val);
        return replace(DATA_PATH_CHARS, val, true);
    }

    public static String dataPath(Path val) {
        return dataPath(val.toString());
    }

    /**
     * Escape a task data file name used in a task script, where `$` is kept as is so the name also
     * works in quoted strings and non-Bash scripts
     */
    public static String scriptPath(String val) {
        checkNewline(val);
        // `${...}` and `$[...]` are expanded by Bash even when the name is escaped by `path`, so they are not supported
        if( val.contains("${") || val.contains("$[") )
            throw new IllegalArgumentException("File name cannot contain '${' or '$[': " + val);
        return path(val);
    }

    // a newline cannot be kept in a single shell word in every context, so such names are not supported
    private static void checkNewline(String val) {
        if( val.contains("\n") )
            throw new IllegalArgumentException("File name cannot contain a newline character: " + val.replace("\n","\\n"));
    }

    public static String path(File val) {
        return path(val.toString());
    }

    public static String path(GString val) {
        return path(val.toString());
    }

    public static String cli(String... args) {
        final List<String> result = new ArrayList<>(args.length);
        for( String it : args )
            result.add(cli(it));
        return String.join(" ", result);
    }

    public static String cli(String arg) {
        if( arg.contains("'") )
            return wildcards(arg);
        final String x = wildcards(arg);
        return x.equals(arg) ? arg : "'" + arg + "'";
    }

    public static String uriPath(Path file) {
        final String scheme = FilesEx.getScheme(file);
        if( "file".equals(scheme) )
            return path(file);

        final String uri = FilesEx.toUriString(file);
        final String prefix = scheme + "://";
        if( !uri.startsWith(prefix) )
            throw new IllegalStateException("URI '" + uri + "' does not match the scheme of its path: " + scheme);
        String loc = uri.substring(prefix.length());
        while( loc.length()>1 && loc.endsWith("/") )
            loc = loc.substring(0,loc.length()-1);
        return prefix + path(loc);
    }

    public static String blanks(String str) {
        return str
                .replaceAll("\n","\\\\n")
                .replaceAll("\t","\\\\t")
                .replaceAll("\r","\\\\r")
                .replaceAll("\f","\\\\f");

    }

    public static String variable(String val) {
        return replace(VAR_CHARS, val, false);
    }

    /**
     * Escape the characters that are special inside a bash double-quoted string, e.g. the argument of `eval "..."`
     */
    public static String doubleQuoted(String val) {
        return val.replaceAll("[\\\\\"$`]", "\\\\$0");
    }
}
