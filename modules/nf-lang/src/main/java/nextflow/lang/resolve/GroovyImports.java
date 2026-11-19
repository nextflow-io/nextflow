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
package nextflow.lang.resolve;

import java.util.Set;

/**
 * The simple names of the classes in the packages that Groovy imports by
 * default besides {@code java.*}: {@code groovy.lang} and
 * {@code groovy.util}. A script can name them, but their members are not
 * known (they are opaque), since nf-lang does not load Groovy.
 *
 * <p>Kept in sync with the Groovy jar by {@code GroovyImportsTest}.
 *
 * @author Ben Sherman <bentshermann@gmail.com>
 */
final class GroovyImports {

    private GroovyImports() {}

    static final Set<String> NAMES = Set.of(
        "AbstractFactory", "AdaptingMetaClass", "BenchmarkInterceptor", "Binding",
        "BufferedIterator", "Buildable", "BuilderSupport", "Category", "CharsetToolkit", "Closure",
        "ClosureComparator", "ClosureException", "ClosureInvokingMethod", "ConfigBinding",
        "ConfigObject", "ConfigSlurper", "Delegate", "DelegatesTo", "DelegatingMetaClass",
        "DelegatingScript", "DeprecationException", "EmptyRange", "Eval", "Expando",
        "ExpandoMetaClass", "ExpandoMetaClassCreationHandle", "Factory", "FactoryBuilderSupport",
        "FactoryInterceptorMetaClass", "FileNameByRegexFinder", "FileTreeBuilder", "GString",
        "GeneratedGroovyProxy", "Grab", "GrabConfig", "GrabExclude", "GrabResolver", "Grapes",
        "GroovyCallable", "GroovyClassLoader", "GroovyCodeSource", "GroovyCollections",
        "GroovyInterceptable", "GroovyObject", "GroovyObjectSupport", "GroovyResourceLoader",
        "GroovyRuntimeException", "GroovyScriptEngine", "GroovyShell", "GroovySystem", "Groovydoc",
        "IFileNameFinder", "IllegalPropertyAccessException", "IncorrectClosureArgumentsException",
        "IndentPrinter", "IntRange", "Interceptor", "Iterables", "Iterators", "Lazy",
        "ListWithDefault", "MapEntry", "MapWithDefault", "MetaArrayLengthProperty",
        "MetaBeanProperty", "MetaClass", "MetaClassImpl", "MetaClassRegistry",
        "MetaClassRegistryChangeEvent", "MetaClassRegistryChangeEventListener",
        "MetaExpandoProperty", "MetaMember", "MetaMethod", "MetaObjectProtocol", "MetaProperty",
        "MissingClassException", "MissingFieldException", "MissingMethodException",
        "MissingPropertyException", "Mixin", "MutableMetaClass", "NamedValue", "Newify", "Node",
        "NodeBuilder", "NodeList", "NodePrinter", "NonEmptySequence", "NumberRange",
        "ObjectGraphBuilder", "ObjectRange", "ObservableList", "ObservableMap", "ObservableSet",
        "OrderBy", "PermutationGenerator", "PropertyAccessInterceptor", "PropertyValue", "Proxy",
        "ProxyGenerator", "ProxyMetaClass", "Range", "ReadOnlyPropertyException", "Reference",
        "ResourceConnector", "ResourceException", "Script", "ScriptException", "Sequence",
        "Singleton", "SpreadListEvaluatingException", "SpreadMap", "SpreadMapEvaluatingException",
        "StringWriterIOException", "TracingInterceptor", "TrampolineClosure", "Tuple", "Tuple0",
        "Tuple1", "Tuple10", "Tuple11", "Tuple12", "Tuple13", "Tuple14", "Tuple15", "Tuple16",
        "Tuple2", "Tuple3", "Tuple4", "Tuple5", "Tuple6", "Tuple7", "Tuple8", "Tuple9", "Writable"
    );

    /**
     * The qualified name of the default-imported Groovy class with the given
     * simple name, or null.
     *
     * @param name
     */
    static String qualifiedName(String name) {
        if( !NAMES.contains(name) )
            return null;
        return (UTIL.contains(name) ? "groovy.util." : "groovy.lang.") + name;
    }

    private static final Set<String> UTIL = Set.of(
        "AbstractFactory", "BufferedIterator", "BuilderSupport", "CharsetToolkit",
        "ClosureComparator", "ConfigBinding", "ConfigObject", "ConfigSlurper", "DelegatingScript",
        "Eval", "Expando", "FactoryBuilderSupport", "Factory", "FactoryInterceptorMetaClass",
        "FileNameByRegexFinder", "FileTreeBuilder", "GroovyCollections", "GroovyScriptEngine",
        "IFileNameFinder", "IndentPrinter", "Iterables", "Iterators", "MapEntry", "NodeBuilder",
        "Node", "NodeList", "NodePrinter", "ObjectGraphBuilder", "ObservableList", "ObservableMap",
        "ObservableSet", "OrderBy", "PermutationGenerator", "ProxyGenerator", "Proxy",
        "ResourceConnector", "ResourceException", "ScriptException"
    );
}
