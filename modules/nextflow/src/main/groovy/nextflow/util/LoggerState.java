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

import java.util.concurrent.atomic.AtomicInteger;

import org.slf4j.Marker;
import org.slf4j.MarkerFactory;

/**
 * Logging state shared by the logger setup and the error formatting.
 *
 * @author Ben Sherman <bentshermann@gmail.com>
 */
public final class LoggerState {

    public static final Marker STICKY = MarkerFactory.getMarker("sticky");

    private static volatile boolean aborted;

    private static final AtomicInteger errCount = new AtomicInteger();

    private static volatile String logFileName;

    private LoggerState() {}

    public static boolean isAborted() { return aborted; }

    public static void setAborted(boolean value) { aborted = value; }

    public static AtomicInteger getErrCount() { return errCount; }

    public static String getLogFileName() { return logFileName; }

    public static void setLogFileName(String value) { logFileName = value; }
}
