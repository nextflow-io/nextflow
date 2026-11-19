#!/usr/bin/env python3
#
#  Copyright 2013-2026, Seqera Labs
#
#  Licensed under the Apache License, Version 2.0 (the "License");
#  you may not use this file except in compliance with the License.
#  You may obtain a copy of the License at
#
#      http://www.apache.org/licenses/LICENSE-2.0
#
#  Unless required by applicable law or agreed to in writing, software
#  distributed under the License is distributed on an "AS IS" BASIS,
#  WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
#  See the License for the specific language governing permissions and
#  limitations under the License.
#

"""
Compare two dump trees produced by CorpusDump, per category.

  diff.py <expected-dir> <actual-dir> [options]

Exits with status 1 if any compared category differs. Warns if the
dumps were made from different corpus commits (corpus.txt).
"""

import argparse
import difflib
import os
import re
import sys

CATEGORIES = ['syntax', 'ast', 'lint', 'format', 'groovy']

# position column of syntax and lint dumps, e.g. `12:5-12:20` or `12:5+4`
POSITION = re.compile(r'^(\d+:\d+)[-+][\d:]+$')

OPEN = '{[(<'
CLOSE = '}])>'


def strip_metadata(line, keys):
    """
    Remove node metadata entries (` {KEY=value, ...}` in ast/groovy dumps)
    whose key is in `keys` ('*' matches any key).
    """
    if ' {' not in line:
        return line
    out = []
    i = 0
    quoted = False
    while i < len(line):
        c = line[i]
        if quoted:
            out.append(c)
            if c == '\\':
                out.append(line[i + 1])
                i += 1
            elif c == '"':
                quoted = False
        elif c == '"':
            quoted = True
            out.append(c)
        elif line.startswith(' {', i):
            end, entries = split_group(line, i + 2)
            kept = [e for e in entries if '*' not in keys and e.split('=', 1)[0] not in keys]
            if kept:
                out.append(' {' + ', '.join(kept) + '}')
            i = end
        else:
            out.append(c)
        i += 1
    return ''.join(out)


def split_group(line, i):
    """
    Split the entries of a `{...}` group starting at index `i` (after the
    brace). Return the index of the closing brace and the entries.
    """
    entries = []
    start = i
    depth = 0
    quoted = False
    while i < len(line):
        c = line[i]
        if quoted:
            if c == '\\':
                i += 1
            elif c == '"':
                quoted = False
        elif c == '"':
            quoted = True
        elif c in OPEN:
            depth += 1
        elif c in CLOSE:
            if depth == 0:
                break
            depth -= 1
        elif depth == 0 and line.startswith(', ', i):
            entries.append(line[start:i])
            start = i + 2
        i += 1
    entries.append(line[start:i])
    return i, entries


def normalize(category, text, args):
    if category not in ('syntax', 'lint'):
        lines = text.splitlines()
    else:
        lines = []
        for line in text.splitlines():
            cols = line.split('\t')
            # syntax: `<range> <message>` or `exception|message ...`
            # lint:   `error|warning <range> <message>`
            if category == 'syntax' and cols[0] in ('exception', 'message'):
                if args.ignore_exceptions:
                    continue
                pos = None
            else:
                pos = 0 if category == 'syntax' else 1
            if pos is not None and pos < len(cols):
                if args.start_only:
                    m = POSITION.match(cols[pos])
                    if m:
                        cols[pos] = m.group(1)
                if args.ignore_messages:
                    cols = cols[:pos + 1]
            lines.append('\t'.join(cols))
        if args.sort:
            lines.sort()
    if args.ignore_meta and category in ('ast', 'groovy'):
        lines = [strip_metadata(l, args.ignore_meta) for l in lines]
    for regex in args.strip:
        lines = [regex.sub('', l) for l in lines]
    if args.drop:
        lines = [l for l in lines if not any(r.search(l) for r in args.drop)]
    return lines


def walk(root):
    result = set()
    if not os.path.isdir(root):
        return result
    for dirpath, _, filenames in os.walk(root):
        for name in filenames:
            result.add(os.path.relpath(os.path.join(dirpath, name), root))
    return result


def read(path):
    with open(path, encoding='utf-8', errors='replace') as f:
        return f.read()


def compare(category, expected, actual, args):
    a_root = os.path.join(expected, category)
    b_root = os.path.join(actual, category)
    a_files = walk(a_root)
    b_files = walk(b_root)
    only_a = sorted(a_files - b_files)
    only_b = sorted(b_files - a_files)
    differ = []
    for rel in sorted(a_files & b_files):
        a = normalize(category, read(os.path.join(a_root, rel)), args)
        b = normalize(category, read(os.path.join(b_root, rel)), args)
        if a != b:
            differ.append((rel, a, b))

    # a file missing on one side counts as empty when its normalized content is empty
    def nonempty(root, files):
        return [f for f in files if normalize(category, read(os.path.join(root, f)), args)]
    only_a = nonempty(a_root, only_a)
    only_b = nonempty(b_root, only_b)

    total = len(a_files | b_files)
    ok = not (only_a or only_b or differ)
    print(f'{category}: {total} files, {len(differ)} differ, {len(only_a)} only in expected, {len(only_b)} only in actual')
    for label, files in (('only in expected', only_a), ('only in actual', only_b)):
        for rel in files[:args.max]:
            print(f'  {label}: {rel}')
        if len(files) > args.max:
            print(f'  ... {len(files) - args.max} more {label}')
    for rel, a, b in differ[:args.max]:
        print(f'  differ: {rel}')
        if args.verbose:
            diff = difflib.unified_diff(a, b, 'expected/' + rel, 'actual/' + rel, n=2, lineterm='')
            for line in list(diff)[:args.context]:
                print('    ' + line)
    if len(differ) > args.max:
        print(f'  ... {len(differ) - args.max} more differ')
    return ok


def main():
    parser = argparse.ArgumentParser(description='Compare two CorpusDump output trees.')
    parser.add_argument('expected')
    parser.add_argument('actual')
    parser.add_argument('-c', '--categories', default=','.join(CATEGORIES),
                        help='comma-separated categories to compare (default: all)')
    parser.add_argument('--ignore-messages', action='store_true',
                        help='syntax/lint: compare positions only, not message text')
    parser.add_argument('--start-only', action='store_true',
                        help='syntax/lint: compare start positions only')
    parser.add_argument('--ignore-exceptions', action='store_true',
                        help='syntax: ignore non-syntax error messages (e.g. parser exceptions)')
    parser.add_argument('--sort', action='store_true',
                        help='syntax/lint: ignore the order of diagnostics')
    parser.add_argument('--ignore-meta', metavar='KEYS',
                        help='ast/groovy: ignore node metadata with these comma-separated keys (* for all)')
    parser.add_argument('--strip', action='append', default=[], type=re.compile, metavar='REGEX',
                        help='remove text matching REGEX from each line before comparing (can be repeated)')
    parser.add_argument('--drop', action='append', default=[], type=re.compile, metavar='REGEX',
                        help='ignore lines matching REGEX (can be repeated)')
    parser.add_argument('--max', type=int, default=20, help='max files to list per category (default: 20)')
    parser.add_argument('-v', '--verbose', action='store_true', help='show a unified diff for each listed file')
    parser.add_argument('--context', type=int, default=40, help='max diff lines per file with -v (default: 40)')
    args = parser.parse_args()
    args.ignore_meta = set(args.ignore_meta.split(',')) if args.ignore_meta else set()

    corpus = [read(os.path.join(d, 'corpus.txt')) if os.path.exists(os.path.join(d, 'corpus.txt')) else None
              for d in (args.expected, args.actual)]
    if corpus[0] != corpus[1]:
        print('warning: corpus.txt differs, the dumps may be of different corpus versions')

    ok = True
    for category in args.categories.split(','):
        if category not in CATEGORIES:
            parser.error(f'unknown category: {category}')
        ok = compare(category, args.expected, args.actual, args) and ok
    sys.exit(0 if ok else 1)


if __name__ == '__main__':
    main()
