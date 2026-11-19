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

/**
 * Spelling suggestions for misspelled names.
 *
 * @author Ben Sherman <bentshermann@gmail.com>
 */
public final class Suggestions {

    private Suggestions() {}

    /**
     * The candidate closest to {@code name}, or null if none is close: a
     * case-insensitive match, or else the smallest edit distance of at most
     * a third of the name's length (at least 1). Ties go to the first candidate.
     */
    public static String closest(String name, Iterable<String> candidates) {
        String best = null;
        var bestDistance = Math.max(name.length(), 3) / 3 + 1;
        for (var candidate : candidates) {
            if (candidate.equals(name) || candidate.isEmpty())
                continue;
            if (candidate.equalsIgnoreCase(name))
                return candidate;
            if (Math.abs(candidate.length() - name.length()) >= bestDistance)
                continue;
            var d = distance(name, candidate);
            if (d < bestDistance) {
                best = candidate;
                bestDistance = d;
            }
        }
        return best;
    }

    /** Levenshtein distance. */
    public static int distance(String a, String b) {
        var prev = new int[b.length() + 1];
        var cur = new int[b.length() + 1];
        for (int j = 0; j <= b.length(); j++)
            prev[j] = j;
        for (int i = 1; i <= a.length(); i++) {
            cur[0] = i;
            for (int j = 1; j <= b.length(); j++) {
                var cost = a.charAt(i - 1) == b.charAt(j - 1) ? 0 : 1;
                cur[j] = Math.min(Math.min(cur[j - 1] + 1, prev[j] + 1), prev[j - 1] + cost);
            }
            var tmp = prev;
            prev = cur;
            cur = tmp;
        }
        return prev[b.length()];
    }

    public static String hint(String suggestion) {
        return suggestion == null ? null : "did you mean `" + suggestion + "`?";
    }
}
