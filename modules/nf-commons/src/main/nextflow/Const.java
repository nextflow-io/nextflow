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

import java.io.File;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.Paths;
import java.util.Arrays;
import java.util.Collections;

/**
 * Application main constants
 *
 * @author Paolo Di Tommaso <paolo.ditommaso@gmail.com>
 */
public class Const {

    public static final String ISO_8601_DATETIME_FORMAT = "yyyy-MM-dd'T'HH:mm:ss'Z'";

    // declared as Object, as in the former Groovy class, for binary compatibility
    public static final Object BOOL_YES = Collections.unmodifiableList(Arrays.asList("true","yes","on"));

    public static final Object BOOL_NO = Collections.unmodifiableList(Arrays.asList("false","no","off"));

    /**
     * The application main package name
     */
    public static final String MAIN_PACKAGE = Const.class.getName().split("\\.")[0];

    /**
     * The application main name
     */
    public static final String APP_NAME = MAIN_PACKAGE;

    /**
     * The application home folder
     */
    public static final Path APP_HOME_DIR = getHomeDir(APP_NAME);

    public static Path sysHome() {
        String home = System.getProperty("user.home");
        if( emptyString(home) || home.equals("?") )
            home = SysEnv.get("HOME");
        if( emptyString(home) )
            throw new IllegalStateException("Unable to detect system home path - Make sure the variable HOME or NXF_HOME is defined in your environment");
        return Path.of(home);
    }

    private static Path getHomeDir(String appname) {
        final String home = SysEnv.get("NXF_HOME");
        final Path result = !emptyString(home) ? Paths.get(home) : sysHome().resolve("." + appname);

        if( !Files.exists(result) && !mkdir(result) ) {
            throw new IllegalStateException("Cannot create path '" + result + "' -- check file system access permission");
        }

        return result;
    }

    private static boolean mkdir(Path path) {
        try {
            Files.createDirectory(path);
            return true;
        }
        catch( IOException e ) {
            return false;
        }
    }

    public static Path getAppCacheDir() {
        return Path.of(SysEnv.get("NXF_CACHE_DIR", ".nextflow"));
    }

    public static final String ROLE_WORKER = "worker";

    public static final String ROLE_MASTER = "master";

    public static final String MANIFEST_FILE_NAME = "nextflow.config";

    public static final String DEFAULT_MAIN_FILE_NAME = "main.nf";

    public static final String DEFAULT_ORGANIZATION = defaultIfEmpty(SysEnv.get("NXF_ORG"), "nextflow-io");

    public static final String DEFAULT_HUB = defaultIfEmpty(SysEnv.get("NXF_HUB"), "github");

    public static final File DEFAULT_ROOT = !emptyString(SysEnv.get("NXF_ASSETS")) ? new File(SysEnv.get("NXF_ASSETS")) : APP_HOME_DIR.resolve("assets").toFile();

    public static final String DEFAULT_BRANCH = "master";

    public static final String SCOPE_SEP = ":";

    private static boolean emptyString(String str) {
        return str == null || str.isEmpty();
    }

    private static String defaultIfEmpty(String value, String defValue) {
        return emptyString(value) ? defValue : value;
    }

}
