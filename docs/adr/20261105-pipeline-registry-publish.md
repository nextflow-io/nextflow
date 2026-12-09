# Pipeline registry publish and install from bundle

- Authors: Jorge Ejarque
- Status: proposed
- Date: 2026-12-07
- Tags: pipelines, registry, cli, publish

## Summary

`nextflow module publish` also publishes pipelines. It validates a pipeline folder and uploads it to the Nextflow registry as a `.tar.gz` bundle, with its metadata taken from the manifest. A release with a bundle is installed and included from it. A release without one (nf-core imports, web-form releases) keeps using its Git commit. Running and pulling a bundle release is left to a later decision. This builds on [Pipeline registry CLI and remote pipeline inclusion](20261103-pipeline-registry-cli.md), and updates its *Install source* decision: a release with a bundle is installed from it.

## Problem Statement

A registry pipeline is installed from the Git commit its release pins. So installing depends on the Git host, and on the repository still existing and being public. There is also no way to publish a pipeline from the CLI: the registry's catalog is filled by the nf-core import and a web form.

## Goals

- **No hard dependency on Git**: a release can be installed from a bundle stored in the registry.
- **Publish from the CLI**: from a local pipeline folder, with a registry token. It also works in CI, with no prompts.
- **Publish only what can be included**: the folder is validated before anything is uploaded.
- **Keep Git-only releases working**: nf-core and web-form releases have no bundle and still use Git.

## Non-goals

- Running and pulling bundle releases (see [Run and pull from bundle](#run-and-pull-from-bundle)).
- Building bundles for nf-core releases (registry side).
- Git provenance for CLI releases (see [Git provenance](#git-provenance)).
- A spec file for pipelines, like a module's `meta.yml`.
- Interactive questions during publish. `-dry-run` shows the name, version, file count, size and checksum.

## Considered Options

Where the installed files come from:

1. **Git only**: keep installing from the pinned commit.
2. **Bundle only**: every release must have a bundle.
3. **Both**: a release may carry a bundle; the client uses it when present and falls back to Git.

How the bundle is uploaded:

1. **One JSON request with the bundle base64-encoded inside**, as module publish does.
2. **Two steps, as for plugins**: a JSON draft, then a streamed multipart upload.
3. **One streamed multipart request**: a JSON metadata part, then the bundle.

Whether a CLI release records Git provenance (repository URL, revision, commit):

1. **From the checkout**, when it is clean and its origin is a public URL.
2. **Never**: a CLI release is identified by its bundle and checksum only.

## Pros and Cons of the Options

### Source: Git only

- Good, because nothing new is needed.
- Bad, because install keeps depending on the Git host.

### Source: Bundle only

- Good, because it matches modules.
- Bad, because the nf-core import would have to build bundles for every release before anything works.

### Source: Both

- Good, because Git-only releases keep working, and bundles remove the Git dependency where they exist.
- Bad, because the client has two install paths. It picks one from the release response.

### Upload: one JSON request

- Good, because it is the module code path.
- Bad, because the whole bundle is held in server memory, base64-encoded. On 2026-11-03 the largest latest-release `.tar.gz` across the 106 active nf-core pipelines was 28 MB (scrnaseq 4.2.0). The registry moved plugins away from this for the same reason.

### Upload: two steps

- Good, because memory use stays flat. The server checks the size when the draft is created, and the checksum while it receives the bundle.
- Bad, because publishing takes two calls, and an unfinished upload blocks its version for up to 5 minutes.

### Upload: one streamed request

- Good, because memory use stays flat, and there is no draft to expire or clean up. The server checks the metadata part before it stores the bundle.
- Bad, because the client sends the whole bundle even when the server refuses the metadata.

### Provenance: from the checkout

- Good, because the registry page links to the source.
- Bad, because the client can't make it reliable: a tag or branch can move, a local commit may never have been pushed, and a clone can have several remotes.

### Provenance: never

- Good, because the release is exactly its bundle, checked by its checksum. No clean-tree check or `-force` is needed.
- Bad, because the registry page has no repository link. The manifest `homePage` can still point to the source.

## Solution or decision outcome

**Both sources, one streamed request and no provenance.** A bundle release has `checksum`, `size`, `downloadCount` and `url`, as a module release does. When a release has a `checksum`, `module install` and includes use the bundle; otherwise they use Git. `module publish` on a pipeline folder validates it, then sends one request: the metadata with the bundle checksum, then the streamed bundle. A CLI release never records Git provenance. The server design is the registry ADR `adr/20261104-pipeline-publish-and-download.md` (seqeralabs/nextflow-registry#441).

## Rationale & discussion

### Publish

- **Command**: `nextflow module publish <dir>`. The [pipeline registry CLI ADR](20261103-pipeline-registry-cli.md) makes the `module` commands cover both kinds. A folder with a `nextflow.config` and no `meta.yml` is a pipeline.
- **Metadata comes from the manifest** in the pipeline's own `nextflow.config`. No other config file is read for it, so the registry metadata matches the manifest in the bundle:
  - **name**: `manifest.name`, in the `scope/name` form.
  - **version**: `manifest.version`, a semantic version as the registry requires.
  - **description**: `manifest.description`, required, as `meta.yml` requires one for a module.
  - **websiteUrl, license**: `manifest.homePage` and `manifest.license`.
  - **authors, maintainers**: from `manifest.contributors` by `contribution` type, as GitHub handles (`@user`) when `github` is set and names otherwise. Without an author contributor, `manifest.author` (comma-separated) gives the authors.
  - **keywords**: not sent yet. The manifest has no keywords option; a follow-up adds `manifest.keywords` and sends it. The registry API already accepts them.
  - There is no `-name` or `-version` option: the manifest is the only source.
- **Main script**: `main.nf`. An include always uses it, and the registry rejects a bundle whose `main.nf` has no entry workflow.
- **Validation**, before anything is uploaded:
  - the name and version are valid, and there is a description;
  - `main.nf` is in the bundle, parses, and has an entry workflow (an unnamed `workflow { }`);
  - `README.md` is in the bundle, as for modules;
  - the bundle is at most 50 MB.

  Publish runs these checks before the upload, so a bundle the registry would refuse is never uploaded.
- **Bundle contents**: everything under the pipeline folder, except:
  - `.git/`, `.module-info`, and folders that hold their own `.module-info` (installed registry modules, which an include installs again);
  - files ignored by Git. In a Git checkout this follows Git's rules: nested `.gitignore` files, `.git/info/exclude`, and tracked files are never ignored. Untracked files that are not ignored are included. Outside Git, only the root `.gitignore` applies;
  - symlinks. In a Git checkout, symlinks and nested repositories are skipped with a warning.
- **Bundle format**: `.tar.gz` with POSIX long names, exec bits kept, a fixed timestamp and no owner names, so the same files always give the same `sha256:` checksum.
- **Upload failures**: publish reports the error and does not retry. Nothing is stored until the server accepts the bundle, so the same command can run again at once. A retry after a lost response would fail with "Release already exists".

### Git provenance

A CLI release records no repository, revision or commit. The client installs the bundle and checks its checksum. Provenance would only add a link, and that link can't be made reliable. Git-only releases keep their pinned commit, which the registry resolves itself.

### Install from bundle

- When the release has a `checksum`, the client downloads the bundle, checks it against that checksum, and extracts it, keeping `tests/`, `modules/` and exec bits, and refusing paths that escape the folder.
- `.module-info` records `artifactChecksum`, the registry checksum of the bundle. A bundle install has no repository, revision or commit.
- Everything else stays as in remote pipeline inclusion: temporary folder, atomic move, checksum, local edits never overwritten.

### Run and pull from bundle

`nextflow run`, `pull` and `clone` cache a pipeline from Git. Until the run cache for bundles is decided, they refuse a bundle release that has no Git commit, with a clear error that points to `module install`. A release with both a bundle and a Git commit still runs from Git. The options are:

- **A local Git repository built from the bundle**, cloned by the run cache.
  - Good: offline runs, `list`, `drop` and `info` work as for Git. Each version is a tag.
  - Bad: Git and bundle releases of one name can't share the cache entry. `pull -all` never gets new versions.
- **A registry repository provider**: the registry host is a Git `RepositoryProvider`. It serves one local Git repository per pipeline, and the run cache clones it.
  - Each release is a tag named after its version. A sync adds the newest version and the requested one. Older versions are added when requested.
  - A Git release is fetched from its pinned commit.
  - For a bundle release, Nextflow creates a Git commit from the bundle files. The commit has a fixed author and date, so the same bundle always gives the same commit ID.
  - Good:
    - `run`, `pull`, `list`, `info`, `view`, `drop` and offline `-r` keep working through `AssetManager`.
    - The commit ID is a 40-character Git SHA.
    - Git submodules with an absolute URL still work.
  - Bad:
    - More code: a JGit transport (the part that fetches a remote) and a generated commit for each bundle.
    - The registry pipeline shares its cache folder with the Git pipeline of the same `scope/name`. A plain `nextflow run scope/name` can run the registry copy.
    - `pull -all` sends no API key, so it can't update private pipelines.
- **An installed copy per version**: every registry release, Git or bundle, is installed once into `$NXF_ASSETS/.registry/<scope>/<name>/<version>/` by the same code as `module install`. It runs from there. A published version never changes, so a copy is never updated.
  - Good:
    - Less code. No Git for bundle releases.
    - One install path for `run` and `module install`.
    - Registry and Git pipelines of the same name never share a folder.
  - Bad:
    - `run` builds the script path outside `AssetManager`.
    - The commit ID of a bundle release is its checksum: 64 hex characters, not a 40-character Git SHA.
    - A Git release loses its submodules.
    - A plain `scope/name` always means the pipeline cloned from Git. `info`, `view` and `drop` need `-hub`, `NXF_HUB` or the registry page URL for a registry pipeline.

In both options the run records the registry page URL as its repository, so lineage shows no links to the source code.

### Registry contract

The client relies on:

- `POST /api/v1/pipelines/{name}/releases`, multipart: a JSON `metadata` part (version, checksum, description, websiteUrl, license, authors, maintainers), then the `payload` part.
- `GET /api/v1/pipelines/{name}/{version}/download` with the `X-NF-Module-Checksum` header, as module downloads.
- The optional `checksum` field on releases; nullable `gitRevision` on releases and `repositoryUrl` on pipelines.
- The `npr-client` methods `publishPipelineRelease` and `downloadPipelineRelease`.

## Open questions

- **Run cache for bundle releases**: which of the options in [Run and pull from bundle](#run-and-pull-from-bundle).
- **Warnings**: whether publish warns about a missing `nextflow_schema.json`, or a pipeline without static types, which can't be included.
- **`manifest.keywords`**: add it to `Manifest` and the config reference, and send it on publish.

## Links

- Builds on: [Pipeline registry CLI and remote pipeline inclusion](20261103-pipeline-registry-cli.md)
- Registry: seqeralabs/nextflow-registry#441 (ADR, spec and implementation)
