# H2 MVStore as the default task cache store

- Authors: Jorge Ejarque
- Status: proposed
- Deciders: Paolo Di Tommaso, Ben Sherman
- Date: 2026-12-23
- Tags: cache, resume, leveldb, mvstore, dependencies

## Summary

The default task cache uses the iq80 Java port of LevelDB, which is no longer maintained. This ADR replaces it with H2 MVStore. Caches written by earlier versions are migrated on `-resume`. It also moves the temporary files of `collectFile` sorting, the only other use of LevelDB, to MVStore.

## Problem Statement

Each session has its own folder, `.nextflow/cache/<session>/`. A new run creates a new session, and `-resume` uses an existing one, so all the runs in a folder are the first run and its resumes. The folder contains:

- `db/`: the LevelDB files, with one entry per task, shared by all the runs of the session. The key is the task hash. The value has the task trace, the input variables, and the number of runs that use the task.
- `index.<runName>`: one file per run, with the hashes of its tasks and whether each one was cached.

`-resume` reads the entries. `nextflow log` and `nextflow clean` read the index of a run, and then the entry of each task. `clean` deletes an entry and its work directory only when no other run uses it.

This ADR replaces `db/` with a single file, `db.mv`, that has the same entries. The index files do not change.

The LevelDB port gets no fixes. It also uses more disk than needed: after a resume of 100k tasks the store takes 1.8x the size of its data.

The new store must fit how the cache is used:

- Keys are task hashes, so they are random. Values are small: the median is 1.1 KB and 99% are under 2.9 KB.
- One thread writes. Many threads read during a resume.
- One process at a time opens a session.
- Any of these threads can be interrupted when a run aborts.

## Goals or Decision Drivers

- Replace LevelDB with a maintained embedded database.
- `-resume`, `nextflow log` and `nextflow clean` keep working on existing caches, with no action from the user.
- No slower than LevelDB for a resume.
- A way back to LevelDB for one or two releases.
- The `CacheFactory` extension point, used by `nf-cloudcache`, does not change.

## Non-goals

- Changing the content of the entries or the format of the `index.<runName>` files.
- Several processes sharing a session cache.

## Considered Options

The store:

- **H2 MVStore**: the key-value store of the H2 database, in pure Java.
- **SQLite**: an SQL database, as a native library.
- **RocksDB** or **LMDB**: key-value stores, as native libraries.
- **MapDB, Xodus, Derby**: pure Java. Rejected because they are no longer maintained, or their maintenance is uncertain.

Resuming a session that has a LevelDB cache:

1. **Migrate**: copy the entries to a new MVStore file when the run opens the cache.
2. **Read-through**: write to MVStore, and read from LevelDB what MVStore does not have.
3. **Keep LevelDB** for that session.

## Pros and Cons of the Options

MVStore and SQLite were benchmarked against LevelDB. RocksDB and LMDB were not.

### H2 MVStore

- Good, because a resume is 2.5 times faster than with LevelDB, and `nextflow log` is 3 times faster.
- Good, because the jar is small (0.4 MB), and it runs on any platform that has a JVM.
- Bad, because a new run is slower: 0.7 s more for 100k tasks.
- Bad, because a killed process loses about the last 1 s of writes. See [Crash during a run](#crash-during-a-run).
- Bad, because an interrupted thread can close the store, which needs extra code. See [Interrupted threads](#interrupted-threads).

### SQLite

- Good, because it is widely used, and its files can be read with standard tools.
- Good, because `nextflow log` is 3 times faster than with LevelDB.
- Bad, because whole runs are 3 to 14 times slower than with LevelDB for 1 KB entries.
- Bad, because the jar is large (12 MB): it includes a native library for each platform.

### RocksDB or LMDB

- Good, because they are maintained and designed for key-value data.
- Bad, because they need a native library for each platform. The RocksDB jar is 101 MB.
- Bad, because LMDB copies whole pages on each write, which is the cost that made SQLite and the default MVStore settings slow.

### Migrate

- Good, because Nextflow uses only one store for each session after the first resume.
- Good, because the LevelDB entries are not changed, so an earlier version can still use them.
- Bad, because the first resume is slower: 6 s for 100k entries, on a laptop that was running other work.
- Bad, because the entries take disk space twice until the session is cleaned.

### Read-through

- Good, because there is no migration time.
- Bad, because two stores stay open for the life of the session, and every update, delete and lock has to deal with both.

### Keep LevelDB

- Good, because it needs the least code.
- Bad, because a session that is resumed for months stays on LevelDB, which delays its removal.

## Solution or decision outcome

MVStore is the default store. It is faster than LevelDB on resume, and it adds a small jar with no native code. A LevelDB cache is migrated when a run opens it, and its files are kept in place. The `NXF_LEGACY_CACHE=true` environment variable keeps LevelDB for sessions that are not on MVStore yet.

## Rationale & discussion

### Store settings

The entries are in one map in `.nextflow/cache/<session>/db.mv`. The dependency is `com.h2database:h2-mvstore:2.4.240`, the version used in the benchmarks.

| Setting | Value | Reason |
|---|---|---|
| Page split size | 2 KB (default 16 KB) | MVStore keeps entries in blocks called pages, and changing one entry rewrites its whole page. Smaller pages mean fewer bytes written. |
| Auto-commit delay | 1 s (default) | A longer delay gives no gain. |
| Compaction | On every close after a run | Old versions of the entries stay in the file until compaction rewrites it. |

Results for 100k entries of 1 KB on AWS:

| | LevelDB | MVStore, 16 KB pages | MVStore, 2 KB pages |
|---|---|---|---|
| New run | 1.6 s | 6.3 s | 2.3 s |
| Resume | 4.6 s | 9.0 s | 1.8 s |
| `nextflow log` | 1.30 s | 0.27 s | 0.39 s |
| Bytes written on resume / data | 5.4x | 11.4x | 2.3x |
| Disk after resume / data | 1.79x | 1.06x | 1.10x |

A new run takes 0.7 s longer in total for 100k tasks.

Results for a pipeline with 200k small tasks:

| | LevelDB | MVStore, 2 KB pages |
|---|---|---|
| Time in cache calls on resume | 79 s | 29 s |
| Cache size after resume | 293 MB | 122 MB |
| Peak memory of the Nextflow process | 1.35 GB | 0.81 GB |

Compaction on close took 1 to 2 s.

### Crash during a run

If the Nextflow process is killed, MVStore loses the writes since the last auto-commit, about 1 s. LevelDB loses almost nothing, because it writes each entry to its log file at once and the operating system keeps it. MVStore keeps the changes in the memory of the process until the commit.

In a test, `kill -9` stopped a run after about 15k of 30k very small tasks. Both caches opened without errors on resume. MVStore ran 128 tasks again, and LevelDB ran 1. The run was completing about 120 tasks per second.

This is accepted. A lost entry makes its task run again, and never gives a wrong result. With tasks that take minutes, 1 s is usually 0 or 1 tasks. A shorter delay would lose less but write more. If the machine itself crashes, both stores can lose more, because LevelDB does not force its writes to disk either.

### Compaction on close

Without compaction, the file grew to 9.8x its data after one resume. Compaction writes the live data to a temporary file and renames it over `db.mv`. It takes 1 to 4 s per 100 MB and needs free space for one more copy.

It always runs, even when there is little space to recover. Every resume updates the reference count of each cached task, so almost every run leaves old versions behind.

If compaction fails, Nextflow logs a warning, deletes the temporary file and keeps `db.mv` as it is. No entries are lost, because they were already saved.

`nextflow log`, `nextflow clean` and the `cleanup` option do not compact. The space freed by `clean` is recovered when the next run of that session closes, or when the session is dropped.

### Problems found in MVStore and their solutions

The next three sections describe differences with LevelDB that would cause problems. Each one is solved in the implementation.

### Interrupted threads

**Problem**: Nextflow interrupts threads when it aborts a run, while the last tasks are still being saved. MVStore reads its file through a Java `FileChannel`, and Java closes it when a thread that is using it is interrupted. In a test, one read from an interrupted thread made every later read and write fail. LevelDB has the problem only in part: on 64-bit JVMs its reads are safe, because it maps its files in memory, but an interrupted write can make every later write fail.

**Solution**: the store opens the file with a small H2 file layer (`FilePathWrapper`) based on `RandomAccessFile`, which an interrupt does not close. In a test with 8 threads and 4,500 interrupts, the store stayed usable, and read times did not change. The file format is the same.

Two alternatives were rejected:

- Running all calls on one private thread is safe, but a read takes 55 µs instead of 4 µs.
- H2 has an `async:` layer for this purpose, but it is not in the `h2-mvstore` jar. It needs the full H2 database jar.

### Write errors

**Problem**: after a failed write, for example because the disk is full, MVStore closes itself and every later read fails. LevelDB does the same: in a test with a full disk, all its reads failed too. The difference is on close. If the last commit fails inside `MVStore.close()`, H2 2.4.240 waits forever, and Nextflow would never exit.

**Solution**: the store calls `commit()` before `close()`. H2 does not report a failed commit on an interrupted thread, so both calls run on a separate thread that nothing interrupts. In tests with a full disk, the failure was then reported at once and the process ended. When only compaction ran out of space, all the entries were kept. The rest is the same as with LevelDB: Nextflow logs a warning, and the tasks that cannot be read run again. The entries already on disk are available on the next resume.

### Session lock

**Problem**: only one process can use a session at a time. MVStore locks its file, but during compaction it releases the lock before it renames the new file over `db.mv`. A process that opened the old file in that moment would lose all its writes.

**Solution**: Nextflow takes its own lock on `.nextflow/cache/<session>/db.lock` before it chooses or opens a store, and holds it until the store is closed. This applies to both stores and to `openForRead`. Nextflow also keeps a list of the sessions open in its own process, and refuses to open one twice. On Linux, a process that closes any handle to a file loses its locks on that file. If the lock is taken, the error message is the same as in earlier versions, except for the path of the lock file.

### Choosing the store

The store is chosen from the files in the session folder. This happens in `open()` and `openForRead()`, under the session lock, because `CacheFactory.newInstance` does not know which of the two will be called:

| Files | Run (`open`) | `log`, `clean`, `cleanup` (`openForRead`) |
|---|---|---|
| `db.mv`, with or without `db/` | MVStore | MVStore |
| `db/CURRENT` only | Migrate, then MVStore | LevelDB |
| `db/CURRENT` only, `NXF_LEGACY_CACHE=true` | LevelDB | LevelDB |
| Neither | New MVStore | Error: missing cache |
| Neither, `NXF_LEGACY_CACHE=true` | New LevelDB | Error: missing cache |

`openForRead` is not read-only, despite its name: `clean` and `cleanup` delete entries through it. It never migrates and never creates a store.

### Migration

1. Open LevelDB, which takes its own lock. This fails if an earlier Nextflow version is using the session.
2. Copy all entries to `db.mv.migrating`, replacing any file left by an interrupted migration.
3. Close the new file and open it again to check the number of entries. H2 can miss a write error when the thread is interrupted.
4. Rename it to `db.mv` in one atomic step, and close LevelDB.

If the process stops before the rename, `db.mv` does not exist and the next resume starts the migration again. If the migration fails, for example because the disk is full, the run stops with an error that mentions `NXF_LEGACY_CACHE`. Continuing with an empty cache would run every task again.

The `db/` folder is not renamed or deleted. An earlier Nextflow version can still resume the session with the entries it had before the migration. Renaming the folder would prevent this. `nextflow clean` deletes both when it drops the session.

This has four limits:

- After the migration the two stores are independent. A version does not see the entries added to the other store, and those tasks run again.
- The reference counts are also independent. If an earlier version resumes a migrated session, `nextflow clean` in the new version can delete work directories that the later run still uses, and the other way round. The user documentation advises against `clean` on a session used by both.
- Earlier versions do not know the session lock, so an earlier version and a new version can open a migrated session at the same time.
- Seqera Platform copies the whole session folder to the work directory (`CacheManager` in `nf-tower`), so it copies both stores for a migrated session.

### Damaged files

H2 opens a truncated file as an empty store. Every task would then run again with no explanation, and `nextflow clean` would find nothing to delete. For this reason, a file without the `entries` map is reported as damaged. The map is saved when the file is created, so a killed run does not look like a damaged file. A file that was not compacted can lose only its last entries when it is truncated. This is not detected, and those tasks run again.

### Opt-out

`NXF_LEGACY_CACHE=true` stops Nextflow from creating `db.mv` files. It does not affect a session that already has one. To take a migrated session back to LevelDB, delete its `db.mv` file and set the variable. The first two limits above then apply.

It is an environment variable and not a config option because it is temporary.

### `collectFile` sorting

`collectFile` keeps the items on disk while it sorts them, in `SortFileCollector` and `MvStoreSort` (`LevelDbSort` before this change). The files are temporary and are deleted when the operator ends, so they need no migration, lock, compaction or opt-out. `NXF_LEGACY_CACHE` does not affect them. They use MVStore with the same file layer as the cache and the default page size.

With the same sorting code on both stores, the output was the same. MVStore was about 40% faster with 200,000 items of 100 bytes. It was not slower with items of up to 1 MB, with 6 collectors at the same time, or with more data than the Java heap.

### Removal of LevelDB

1. **First release**: MVStore is the default, and `collectFile` uses it too. `NXF_LEGACY_CACHE` is available.
2. **One or two stable releases later**: remove `NXF_LEGACY_CACHE`. LevelDB is only used to read and migrate old caches.
3. **At least one stable release after that**: remove the LevelDB store. A session that only has `db/` fails with a message that names the last version able to migrate it.

Step 3 also removes the `org.iq80.leveldb` dependency, because nothing else uses it.

### File format

MVStore changed its file format between H2 1.4 and 2.x. A file written by 2.4.240 was read and updated by 2.6.260, and then read again by 2.4.240. The tests include a file written by an earlier MVStore version, so that an upgrade that cannot read it fails the build.

### Checks before release

Locking and compaction on network file systems (NFS, Lustre, EFS) have not been tested.

## Links

- [H2 MVStore documentation](https://h2database.com/html/mvstore.html)
