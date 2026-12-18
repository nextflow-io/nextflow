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

import java.text.SimpleDateFormat;
import java.util.ArrayList;
import java.util.Date;
import java.util.List;
import java.util.Properties;
import java.util.StringTokenizer;
import java.util.TimeZone;

import org.slf4j.Logger;
import org.slf4j.LoggerFactory;

/**
 * Model app build information
 *
 * @author Paolo Di Tommaso <paolo.ditommaso@gmail.com>
 */
public class BuildInfo {

    private static final Logger log = LoggerFactory.getLogger(BuildInfo.class);

    // same as Bolts.DATETIME_FORMAT
    private static final String DATETIME_FORMAT = "dd-MM-yyyy HH:mm";

    private static Properties properties;

    static {
        final String BUILD_INFO = "/META-INF/build-info.properties";
        properties = new Properties();
        try {
            properties.load( BuildInfo.class.getResourceAsStream(BUILD_INFO) );
        }
        catch( Exception e ) {
            final String msg = e.getMessage();
            log.warn("Unable to parse " + BUILD_INFO + " - Cause " + (msg != null && !msg.isEmpty() ? msg : e.toString()));
        }
    }

    public static Properties getProperties() { return properties; }

    public static String getVersion() { return properties.getProperty("version"); }

    public static String getCommitId() { return properties.getProperty("commitId"); }

    public static String getBuildNum() { return properties.getProperty("build"); }

    public static long getTimestampMillis() { return Long.parseLong(properties.getProperty("timestamp").trim()); }

    public static String getTimestampUTC() {
        return format(TimeZone.getTimeZone("UTC"));
    }

    public static String getTimestampLocal() {
        return format(TimeZone.getDefault());
    }

    private static String format(TimeZone tz) {
        final SimpleDateFormat fmt = new SimpleDateFormat(DATETIME_FORMAT);
        fmt.setTimeZone(tz);
        return fmt.format(new Date(getTimestampMillis())) + " " + tz.getDisplayName( true, TimeZone.SHORT );
    }

    public static String getTimestampDelta() {
        if( getTimestampUTC().equals(getTimestampLocal()) ) {
            return "";
        }

        final List<String> utc = tokenize(getTimestampUTC());
        final List<String> loc = tokenize(getTimestampLocal());

        final String result = utc.get(0).equals(loc.get(0))
            ? String.join(" ", loc.subList(1, loc.size()))
            : String.join(" ", loc);
        return "(" + result + ")";
    }

    // same as Groovy's String.tokenize(' ')
    private static List<String> tokenize(String str) {
        final List<String> result = new ArrayList<>();
        final StringTokenizer tokens = new StringTokenizer(str, " ");
        while( tokens.hasMoreTokens() )
            result.add(tokens.nextToken());
        return result;
    }

    public static String getFullVersion() {
        return getVersion() + "_" + getCommitId();
    }

}
