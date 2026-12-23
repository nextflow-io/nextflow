# Registry API key per registry

- Authors: Jorge Ejarque
- Status: proposed
- Date: 2026-12-15
- Tags: registry, auth, config

## Summary

`registry.apiKey` can be one key for the primary registry, or a map from registry host to key. A registry that gets no key is treated as public.

## Problem Statement

`registry.url` can list several registries, for example a private registry and the public registry. `registry.apiKey` (or `NXF_REGISTRY_TOKEN`) is one key, sent only to the primary (first) registry (nextflow-io/nextflow#8167, nextflow-io/nextflow#8211). So only one registry can be private, and it must be listed first.

## Goals

- A key reaches only the registry it belongs to.
- An existing `registry.apiKey` string and `NXF_REGISTRY_TOKEN` keep working.
- Plugins, modules and pipelines use the same rules.

## Non-goals

- Different keys for two registries on the same host and port.

## Considered Options

1. Keep the key only for the first registry in `registry.url` (the current behaviour).
2. Make `registry.url` a map from registry URL to key, with an empty key for public registries.
3. Let `registry.apiKey` be a string or a map from registry host to key.

## Pros and Cons of the Options

### 1. Key only to the first registry

- Good, because the config does not change.
- Bad, because the list order decides who gets the key. This is easy to get wrong.
- Bad, because only one registry can be private.

### 2. `registry.url` as a map from URL to key

```groovy
registry.url = ['https://registry.myorg.com/api': env('MYORG_TOKEN'), 'https://registry.nextflow.io/api': '']
```

- Good, because each URL is next to its key.
- Bad, because `registry.url` changes type. Today it is a string or a list.
- Bad, because the run config sent to Platform and stored in lineage hides secrets by option name. Values under `url` are not hidden.
- Bad, because the key matches only the exact URL string.

### 3. `registry.apiKey` as a string or a host map

```groovy
registry.apiKey.'registry.myorg.com' = env('MYORG_TOKEN')
```

- Good, because a string works as before.
- Good, because the keys stay under `apiKey`, so the run config sent to Platform and stored in lineage hides them.
- Good, because the host matches every URL of a registry. The scheme and the path do not matter.
- Good, because `host:port` matches a registry on a port that is not the default.
- Bad, because one option has two types.
- Bad, because the v1 config parser does not accept the block form `apiKey { 'host' = '...' }`. The dot form and the map literal work with both parsers.

## Solution or decision outcome

Option 3. Nextflow picks the key for a registry URL with these rules, in order:

1. If `registry.apiKey` is a map: the entry for the URL host (`host:port` for a port that is not the default). With no entry, no key. `NXF_REGISTRY_TOKEN` is not used.
2. If `registry.apiKey` is a string: that key, for the primary registry. `module publish` also sends it to its target, because the user names that registry.
3. If `registry.apiKey` is not set or empty: `NXF_REGISTRY_TOKEN`, with the same rules as rule 2.
4. Else no key.

A pipeline address can name the default registry when it is not in `registry.url`. That registry gets no key. When `registry.url` is not set, the default registry is the configured one and gets the key.

## Rationale & discussion

Option 3 keeps the keys under `apiKey`, where they are hidden, and keeps string configs working.

Modules are resolved with npr-client, the Nextflow registry client library. npr-client takes one key per registry with `RegistryClient.withApiKeys` (seqeralabs/nextflow-registry#479). On a redirect, npr-client sends the key only if the new URL has the same scheme, host and port.

## Links

- nextflow-io/nextflow#8167: send the registry token on plugin registry calls.
- nextflow-io/nextflow#8210: `registry.apiKey` as a host map.
- seqeralabs/nextflow-registry#479: per-registry key in npr-client.
