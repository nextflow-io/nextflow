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

package nextflow.util

import java.nio.file.DirectoryNotEmptyException
import java.nio.file.FileAlreadyExistsException
import java.nio.file.NoSuchFileException
import java.nio.file.Path
import java.util.regex.Pattern

import ch.qos.logback.classic.Level
import ch.qos.logback.classic.spi.ILoggingEvent
import ch.qos.logback.classic.spi.ThrowableProxy
import ch.qos.logback.core.CoreConstants
import groovy.transform.CompileStatic
import groovy.transform.PackageScope
import groovyx.gpars.dataflow.DataflowReadChannel
import groovyx.gpars.dataflow.DataflowWriteChannel
import nextflow.Session
import nextflow.exception.AbortOperationException
import nextflow.exception.PlainExceptionMessage
import nextflow.exception.ProcessException
import nextflow.exception.ScriptRuntimeException
import nextflow.extension.OpCall
import nextflow.script.BaseScript
import nextflow.script.ChainableDef
import nextflow.script.ComponentDef
import nextflow.script.CompositeDef
import nextflow.script.FunctionDef
import nextflow.script.ScriptMeta
import nextflow.script.WorkflowBinding
import nextflow.script.WorkflowDef
import org.apache.commons.lang3.exception.ExceptionUtils
import org.slf4j.Logger
import org.slf4j.LoggerFactory
import org.slf4j.Marker
/**
 * Helper class to setup the logging subsystem
 *
 * @author Paolo Di Tommaso <paolo.ditommaso@gmail.com>
 */
@CompileStatic
class LoggerHelper {

    static private Logger log = LoggerFactory.getLogger(LoggerHelper)

    static final public Marker STICKY = LoggerState.STICKY

    static private String STARTUP_ERROR = 'startup failed:\n'

    /**
     * Format a logging event
     *
     * @param event The logging event
     * @param session Nextflow session object
     * @return the formatted logging message
     */
    static String fmtEvent(ILoggingEvent event, Session session, boolean newLine) {
        final buffer = new StringBuilder(512);
        if( event.level == Level.INFO ) {
            buffer .append(event.getFormattedMessage())
        }
        else if( event.level == Level.ERROR ) {
            def error = ( event.getThrowableProxy() instanceof ThrowableProxy
                    ? (event.getThrowableProxy() as ThrowableProxy).throwable
                    : null) as Throwable

            appendFormattedMessage(buffer, event, error, session)
        }
        else {
            buffer
                    .append( event.getLevel().toString() ) .append(": ")
                    .append(event.getFormattedMessage())
        }

        if( newLine )
            buffer.append(CoreConstants.LINE_SEPARATOR)

        return buffer.toString()
    }

    /**
     * Find out the script line where the error has thrown
     */
    static protected void appendFormattedMessage( StringBuilder buffer, ILoggingEvent event, Throwable fail, Session session) {
        final className = session?.script?.getClass()?.getName()
        final message = event.getFormattedMessage()
        final quiet = fail instanceof AbortOperationException || fail instanceof ProcessException || fail instanceof ScriptRuntimeException
        final normalize = { String str -> str ?. replace("${className}.", '')}
        List error = fail ? findErrorLine(fail) : null

        // error string is not shown for abort operation
        if( !quiet ) {
            buffer.append("ERROR ~ ")
        }

        // add the log message
        if( fail instanceof MissingPropertyException ) {
            def name = fail.property ?: fail.messageWithoutLocationText
            buffer.append("No such variable: ${name}")
        }
        else if( fail instanceof MissingMethodException ) {
            buffer.append(getMissingMethodMessage(fail))
        }
        else if( fail instanceof NoSuchFieldException ) {
            buffer.append("No such field: ${normalize(fail.message)}")
        }
        else if( fail instanceof NoSuchFileException ) {
            buffer.append("No such file or directory: ${normalize(fail.message)}")
        }
        else if( fail instanceof FileAlreadyExistsException ) {
            buffer.append("File or directory already exists: $fail.message")
        }
        else if( fail instanceof ClassNotFoundException ) {
            buffer.append("Class not found: ${normalize(fail.message)}")
        }
        else if( fail instanceof NoClassDefFoundError) {
            buffer.append("Class definition not found: ${normalize(fail.message)}")
        }
        else if( fail instanceof DirectoryNotEmptyException ) {
            buffer.append("Unable to delete not empty directory: $fail.message")
        }
        else if( fail instanceof UnknownHostException ) {
            buffer.append("Unknown network host: $fail.message")
        }
        else if( message && message.startsWith(STARTUP_ERROR))  {
            buffer.append(formatStartupErrorMessage(message))
        }
        else if( message && !message.startsWith('@') ) {
            buffer.append(normalize(message))
        }
        else if( fail ) {
            buffer.append( normalize(fail.message) ?: "Unexpected error [${fail.class.simpleName}]" )
        }
        else {
            buffer.append("Unexpected error")
        }
        if( fail instanceof PlainExceptionMessage )
            return

        buffer.append(CoreConstants.LINE_SEPARATOR)
        buffer.append(CoreConstants.LINE_SEPARATOR)

        // extra formatting
        if( error ) {
            buffer.append(errorDetailsMsg(error))
        }
        else if( LoggerState.logFileName && !quiet ) {
            buffer.append(" -- Check '${LoggerState.logFileName}' file for details")
        }
    }

    static private String errorDetailsMsg(List<String> error) {
        return " -- Check script '${error[0]}' at line: ${error[1]} or see '${LoggerState.logFileName}' file for more details"
    }

    @PackageScope
    static String formatStartupErrorMessage( String message ) {
        message.replace(STARTUP_ERROR,'').replaceFirst(/^_nf_script_[a-z0-9]+: *[0-9]+: */,'')
    }

    static String getMissingMethodMessage(MissingMethodException error) {
        try {
            return error.class==MissingMethodException ? getMissingMethodMessage0(error) : error.message
        }
        catch( Throwable e ) {
            return error?.message
        }
    }

    private static String getMissingMethodMessage0(MissingMethodException error) {
        def name = error.getMethod()
        def type = error.getType()
        def args = error.getArguments()

        String left = fmtType(type)

        String right = args?.collect { fmtValue(it) }?.join(', ')

        if( name == 'or' )
            return "Invalid invocation of operator | (pipe) with left operand: $left and right operand: $right"

        String msg
        def hasLeftTarget = !WorkflowBinding.isAssignableFrom(type) && !BaseScript.isAssignableFrom(type)
        def found = type.getMethods().find { it.name == name }
        if( found ) {
            msg = "Invalid method invocation `$name` with arguments: $right"
            if( hasLeftTarget ) msg += " on $left"
        }
        else {
            msg = "Unknown method invocation `$name`"
            if( hasLeftTarget ) msg += " on $left"
            def tips = type.getMethods().collect { it.name }.closest(name)
            if( tips )
                msg += " -- Did you mean?\n" + tips.sort().collect { "  $it"}.join('\n')
        }

        return msg
    }

    static String formatErrMessage(String message, Throwable error) {
        try {
            final line = findErrorLine(error)
            return line ? message + errorDetailsMsg(line) : message
        }
        catch (Throwable t) {
            log.debug "Unable to determine script line for error: $error", t
            return message
        }
    }

    static List<String> findErrorLine( Throwable e ) {
        return findErrorLine(e, ScriptMeta.allScriptNames())
    }

    static List<String> findErrorLine( Throwable e, Map<String, Path> allNames ) {
        final lines = getErrorLines(e)
        for( final line : lines ) {
            final error = getErrorLine(line, allNames)
            if( error )
                return error
        }
        return null
    }

    @PackageScope
    static String[] getErrorLines(Throwable e) {
        try {
            return ExceptionUtils.getStackTrace(e).split('\n')
        }
        catch( Throwable t ) {
            log.warn "Something went wrong while formatting the error stack trace | ${t.message ?: t}", e
            return Collections.emptyList() as String[]
        }
    }

    static private Pattern ERR_LINE_REGEX = ~/\((Main|_nf_script_[0-9a-f]{16}):(\d*)\)$/

    @PackageScope
    static List<String> getErrorLine( String str, Map<String,Path> allNames ) {
        def m = ERR_LINE_REGEX.matcher(str)
        if( m.find() ) {
            def name = m.group(1)
            def line = m.group(2)
            if( allNames[name] ) {
                final pwd = System.getProperty("user.dir")
                def script = allNames[name].toUriString()
                if( script.startsWith(pwd) ) {
                    script = script.substring(pwd.length())
                    while( script.startsWith('/') )
                        script = script.substring(1)
                }

                return [ script, line ]
            }
        }
        return null
    }

    static private char OPEN_CH = '[' as char
    static private char CLOSE_CH = ']' as char
    static private char SLASH_CH = '/' as char
    static private char ZERO_CH = '0' as char
    static private char NINE_CH = '9' as char
    static private char ALPHA_CH = 'a' as char
    static private char EFFE_CH = 'f' as char

    static boolean isHashLogPrefix(String str) {
        if( str?.length()<10 )
            return false
        if( str.charAt(0) != OPEN_CH )
            return false
        if( str.charAt(3) != SLASH_CH )
            return false
        if( str.charAt(10) != CLOSE_CH )
            return false
        if( !isHex(str.charAt(1)) )
            return false
        if( !isHex(str.charAt(2)) )
            return false

        for( int i=4; i<10; i++ ) {
            if( !isHex(str.charAt(i)))
                return false
        }

        return true
    }

    static protected boolean isHex(char ch) {
        (ch >= ZERO_CH && ch <= NINE_CH) || (ch >= ALPHA_CH && ch <= EFFE_CH)
    }


    static String fmtValue( obj ) {
        if( obj instanceof ComponentDef )
            return obj.getSignature()
        if( obj != null )
            return "$obj (${obj.getClass().getName()})"
        return 'null'
    }

    static String fmtType( ChainableDef obj ) {
        if( obj instanceof ComponentDef )
            return obj.getSignature()
        if( obj != null )
            return "$obj.type '$obj.name'"
        else
            return "component null"
    }

    static String fmtType( OpCall obj ) {
        return obj ? "operator '${obj?.getMethodName()}'" : "operator null"
    }

    static String fmtType( Object type ) {
        if( type instanceof Class ) {
            if( DataflowWriteChannel.isAssignableFrom(type) || DataflowReadChannel .isAssignableFrom(type) )
                return 'channel type'
            if( ComponentDef.isAssignableFrom(type) )
                return 'process type'
            if( FunctionDef.isAssignableFrom(type) )
                return 'function type'
            if( WorkflowDef.isAssignableFrom(type) )
                return 'workflow type'
            if( CompositeDef.isAssignableFrom(type) )
                return 'expression type'
            if( OpCall.isAssignableFrom(type) )
                return 'operator type'

            return type.getSimpleName() + ' type'
        }

        if( type instanceof ChainableDef )
            return fmtType((ChainableDef)type)

        if( type instanceof OpCall )
            return fmtType((OpCall)type)

        if( type instanceof DataflowWriteChannel || type instanceof DataflowReadChannel )
            return "channel object"

        type == null ? "null object" : "${type.getClass().getSimpleName()} object"
    }
}
