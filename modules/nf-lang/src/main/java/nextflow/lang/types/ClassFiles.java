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
package nextflow.lang.types;

import java.io.DataInputStream;
import java.io.IOException;
import java.io.InputStream;
import java.lang.reflect.Method;
import java.util.HashMap;
import java.util.Map;

/**
 * Read the order of the methods of a class from its class file, which
 * reflection does not give.
 *
 * @author Ben Sherman <bentshermann@gmail.com>
 */
final class ClassFiles {

    private ClassFiles() {}

    /**
     * The index of each method of a class in its class file, by name and
     * descriptor (e.g. {@code min(II)I}), or an empty map if the class file
     * cannot be read.
     *
     * @param c
     */
    static Map<String,Integer> methodOrder(Class<?> c) {
        var name = c.getName();
        var resource = name.substring(name.lastIndexOf('.') + 1) + ".class";
        try( var in = c.getResourceAsStream(resource) ) {
            return in != null ? read(in) : Map.of();
        }
        catch( IOException | RuntimeException e ) {
            return Map.of();
        }
    }

    private static Map<String,Integer> read(InputStream stream) throws IOException {
        var in = new DataInputStream(stream);
        if( in.readInt() != 0xCAFEBABE )
            return Map.of();
        in.readUnsignedShort();
        in.readUnsignedShort();
        var count = in.readUnsignedShort();
        var utf8 = new String[count];
        for( int i = 1; i < count; i++ ) {
            var tag = in.readUnsignedByte();
            switch( tag ) {
                case 1 -> utf8[i] = in.readUTF();
                case 3, 4 -> in.skipNBytes(4);
                case 5, 6 -> { in.skipNBytes(8); i++; }
                case 7, 8, 16, 19, 20 -> in.skipNBytes(2);
                case 9, 10, 11, 12, 17, 18 -> in.skipNBytes(4);
                case 15 -> in.skipNBytes(3);
                default -> throw new IOException("invalid constant pool tag " + tag);
            }
        }
        in.skipNBytes(6);
        in.skipNBytes(2L * in.readUnsignedShort());
        var fields = in.readUnsignedShort();
        for( int i = 0; i < fields; i++ ) {
            in.skipNBytes(6);
            skipAttributes(in);
        }
        var methods = in.readUnsignedShort();
        var result = new HashMap<String,Integer>();
        for( int i = 0; i < methods; i++ ) {
            in.skipNBytes(2);
            var methodName = utf8[in.readUnsignedShort()];
            var descriptor = utf8[in.readUnsignedShort()];
            result.putIfAbsent(methodName + descriptor, i);
            skipAttributes(in);
        }
        return result;
    }

    private static void skipAttributes(DataInputStream in) throws IOException {
        var count = in.readUnsignedShort();
        for( int i = 0; i < count; i++ ) {
            in.skipNBytes(2);
            in.skipNBytes(in.readInt() & 0xFFFFFFFFL);
        }
    }

    /** The JVM descriptor of a method, e.g. {@code (II)I}. */
    static String descriptor(Method method) {
        var result = new StringBuilder("(");
        for( var p : method.getParameterTypes() )
            result.append(descriptor(p));
        result.append(')').append(descriptor(method.getReturnType()));
        return result.toString();
    }

    private static String descriptor(Class<?> c) {
        if( c.isArray() )
            return c.getName().replace('.', '/');
        if( c == void.class ) return "V";
        if( c == boolean.class ) return "Z";
        if( c == byte.class ) return "B";
        if( c == char.class ) return "C";
        if( c == short.class ) return "S";
        if( c == int.class ) return "I";
        if( c == long.class ) return "J";
        if( c == float.class ) return "F";
        if( c == double.class ) return "D";
        return "L" + c.getName().replace('.', '/') + ";";
    }
}
