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
package nextflow.script.dsl;

import java.util.List;
import java.util.Map;

import nextflow.script.types.ParamsMap;
import nextflow.script.types.shim.Closure;

/**
 * DSL scope for the workflow output definition.
 *
 * @author Ben Sherman <bentshermann@gmail.com>
 */
public interface OutputDsl extends DslScope {

    @Constant("args")
    @Description("""
        List of positional arguments specified on the command line.
    """)
    List<String> getArgs();

    @Constant("params")
    @Description("""
        Record of pipeline parameters specified in the config file or on the command line.
    """)
    ParamsMap getParams();

    @Description("""
        *Currently only supported for S3.*

        Specify the media type a.k.a. [MIME type](https://developer.mozilla.org/en-US/docs/Web/HTTP/Basics_of_HTTP/MIME_Types) of published files (default: `false`). Can be a string (e.g. `'text/html'`), or `true` to infer the content type from the file extension.
    """)
    void contentType(String value);
    void contentType(boolean value);

    @Description("""
        Enable or disable publishing (default: `true`).
    """)
    void enabled(boolean value);

    @Description("""
        When `true`, the workflow will not fail if a file can't be published for some reason (default: `false`).
    """)
    void ignoreErrors(boolean value);

    @Description("""
        When `true`, files that do not originate from the work directory, such as input files, are also published (default: `false`).
    """)
    void includeInputs(boolean value);

    @Description("""
        Create an index file of the values that were published.
    """)
    void index(Closure closure);

    @Description("""
        Specify a label to be applied to every published file. Can be specified multiple times.
    """)
    void label(String value);

    @Description("""
        The file publishing method (default: `'symlink'`).
    """)
    void mode(String value);

    @Description("""
        When `true` any existing file in the specified folder will be overwritten (default: `'standard'`).
    """)
    void overwrite(boolean value);
    void overwrite(String value);

    @Description("""
        Specify the publish path relative to the output directory (default: the target name).
    """)
    void path(String value);
    void path(Closure value);

    @Description("""
        *Currently only supported for S3.*

        Specify the storage class for published files.
    """)
    void storageClass(String value);

    @Description("""
        *Currently only supported for S3.*

        Specify arbitrary tags for published files.
    """)
    void tags(Map<String,String> value);

    interface IndexDsl extends DslScope {

        @Description("""
            When `true`, the keys of the first record are used as the column names (default: `false`). Can also be a list of column names.
        """)
        void header(boolean value);
        void header(List<String> value);
        void header(String... value);

        @Description("""
            The name of the index file relative to the target path (required).
        """)
        void path(String value);

        @Description("""
            The character used to separate values (default: `','`).
        """)
        void sep(String value);

    }

}
