# lis-autocontent

Reads a checkout of [datastore-metadata](https://github.com/legumeinfo/datastore-metadata)
and writes what the Legume Information System's services deploy from:

| Command | Writes | For |
| --- | --- | --- |
| `populate-catalog` | `catalog.json`, one document describing the whole Data Store | DSCensor, Legumista |
| `populate-gcv` | the federated Genome Context Viewer's source inventory and load scripts | gcv-docker-compose |
| `populate-jbrowse2` | the `jbrowse` commands that build all-genera's JBrowse 2 config | JBrowse 2 |
| `populate-divbrowse` | a Divbrowse `docker-compose.yml` | Divbrowse |
| `populate-jekyll` | genus and species resource YAML | the LIS Jekyll site |
| `populate-blast` | `makeblastdb` commands for genomes and protein sets | BLAST |
| `populate-dscensor` | one DSCensor node per file | DSCensor |

The first four read the checkout alone, offline, unless `populate-catalog` is given
`--verify`. `populate-jekyll`, `populate-blast` and `populate-dscensor` also make requests
to the live Data Store.

## Requirements

- Python 3.10 or later; CI tests 3.10 and 3.13.
- [JBrowse 2's CLI](https://jbrowse.org/jb2/docs/combined/) for `populate-jbrowse2`, and
  [BLAST+](https://ftp.ncbi.nlm.nih.gov/blast/executables/blast+/LATEST/) with `curl` for
  `populate-blast`, unless they only print their commands (`--cmds_only`).

## Install

```
python3 -m venv lis_autocontent_env      # optional
. ./lis_autocontent_env/bin/activate     # optional
pip install .
```

## Develop

```
git clone https://github.com/legumeinfo/LIS-autocontent.git
cd LIS-autocontent
pip install -e '.[dev]'
pre-commit install
pytest
pylint src/lis_autocontent
```

Golden tests compare generated artifacts with reviewed copies in `tests/data/`: the
catalog, the CLI's outputs (BLAST and JBrowse 2 commands, DSCensor nodes, Jekyll YAML) and
the GCV tree. If one fails because the change is intended, regenerate the copies with
`LIS_UPDATE_EXPECTED=1 pytest` and review the diff before committing it. The Divbrowse
reference, `tests/data/divbrowse/`, is legumeinfo/divbrowse's own hand-edited compose file:
the output must equal it, and it is never regenerated.

`tests/test_filetypes.py` compares `filetypes.yml` with datastore-specifications on
GitHub, and skips that check offline. [AGENTS.md](AGENTS.md) is the contributor guide.

## Run

```
$ lis-autocontent --help
Usage: lis-autocontent [OPTIONS] COMMAND [ARGS]...

Commands:
  populate-blast      CLI entry for populate-blast
  populate-catalog    CLI entry for populate-catalog
  populate-divbrowse  CLI entry for populate-divbrowse
  populate-dscensor   CLI entry for populate-dscensor
  populate-gcv        CLI entry for populate-gcv
  populate-jbrowse2   CLI entry for populate-jbrowse2
  populate-jekyll     CLI entry for populate-jekyll
```

Every command reads the checkout at `--from_github` (default `./datastore-metadata`) and
logs to `./populate-<command>.log` (`--log_file`, `--log_level`).

## The catalog

`populate-catalog` describes the **whole** Data Store in one JSON document, with **no
network access and no taxa list**:

```
lis-autocontent populate-catalog --from_github ./datastore-metadata \
    --catalog_out ./autocontent/catalog.json
```

It joins the metadata layers the datastore specification guarantees -- `README`
(provenance, DOI, taxonomy, assembly conventions), `CHECKSUM` (the file list) and
`MANIFEST` (per-file descriptions and application tags) -- then links annotations to the
genomes they derive from and inherits assembly conventions along that edge. It also
carries taxon descriptions, genome pairs parsed from synteny and alignment file names, and
the Gene Function Registry's records. The committed BUSCO summaries are parsed, but their
metrics are withheld from the document for now.

The reading is done by `DatastoreIndex`
([`src/lis_autocontent/datastore_files.py`](src/lis_autocontent/datastore_files.py)), an
in-memory index of every collection and file in the checkout that Python callers can
query directly; `populate-catalog` serializes it. Against datastore-metadata's `main` on
2026-12-30 it read 1,097 collections and 7,174 data files in about 2 seconds. Feed the
result to DSCensor with `dscensor --catalog ./autocontent/catalog.json`.

### Collections that publish no CHECKSUM

462 of those 1,097 collections (42%), nearly every `qtl`, `maps` and `gwas` one, publish
no CHECKSUM, and CHECKSUM is the only enumeration that lists a collection's files. For
those, `populate-catalog` builds the file list from the datastore's own documented
convention -- `{abbrev}.{identifier}.{content}.{ext}`, with the content vocabulary vendored
in [`src/lis_autocontent/filetypes.yml`](src/lis_autocontent/filetypes.yml) from
[datastore-specifications](https://github.com/legumeinfo/datastore-specifications).

Add `--verify` to confirm each constructed filename with a HEAD request before it enters
the catalog, about 1,650 requests and 90 seconds. `LIS_CATALOG_PROBE_TIMEOUT` (default 20
seconds) and `LIS_CATALOG_PROBE_WORKERS` (default 8) tune the probes:

```
lis-autocontent populate-catalog --from_github ./datastore-metadata --verify
```

The difference is recorded, never assumed. Every file carries a `src`, and every
collection an `index_status`:

| `index_status` | file `src` | meaning |
|---|---|---|
| `known` | `checksum` | listed in CHECKSUM; authoritative |
| `verified` | `verified` | built from the convention, HEAD-confirmed to exist |
| `inferred` | `predicted` | built from the convention, not checked |
| `unknown` | — | no CHECKSUM and no documented convention |

Consumers (DSCensor, the Legumista MCP server, JBrowse and BLAST config) read these labels
and report them; **none of them re-derives filenames**, so the convention lives in one
place.

Two properties worth preserving if you change it:

* **The build never touches the network unless you pass `--verify`.** That is what lets
  it re-run on every metadata push.
* **`index_status` is tri-state.** `"known"` means the collection published a CHECKSUM and
  its file list is authoritative. `"unknown"` means it did not and no convention applies,
  so an empty file list says nothing about whether indexes exist. Collapsing that into
  "no indexes" would report streamable data as unreadable.

### JBrowse placements

Given all-genera's deployed JBrowse 2 config, the catalog also records where each
collection appears on it. all-genera's `robots.txt` forbids fetching the config, so a copy
is committed here as [`all-genera.json`](all-genera.json) and the build stays offline:

```
lis-autocontent populate-catalog --from_github ./datastore-metadata \
    --jbrowse_config all-genera.json --jbrowse_report jbrowse-report.md
```

The catalog gains `jbrowse_instances`, all-genera's URL and `status`, and on each
collection all-genera serves, a `jbrowse` list: the instance, its assembly names and, for
track-bearing collections, each track's `id`, `type`, `file` and `index`. Tracks are
placed by their data URL, not by predicted names. With an unreadable config, all-genera is
`unavailable`: nothing is known about what it serves, which is not the same as serving
nothing. Without `--jbrowse_config`, the catalog has no JBrowse section.

`--jbrowse_report` writes a Markdown summary: tracks on the Data Store in no known
collection, tracks naming files or indexes their collection doesn't publish, genome and
annotation collections all-genera doesn't serve, and how all-genera differs from the plan
`populate-jbrowse2` builds.

### GCV placements

The catalog also records which federated GCV source loads each annotation, from the
packaged `gcv.yml` by default (`--gcv_config` names another; an empty value leaves GCV
out). It gains `gcv_sources`, each source's name, family base, `status`, viewer URL and
API, and on each annotation a source loads, a `gcv` list naming the sources. A source is
`ok` when every member resolves in the checkout as `populate-gcv` would load it. Otherwise,
or when it is served from an existing database (`snapshot`), it is `unavailable` with a
`detail`, and places nothing: what its database holds is then unknown.

### Published builds

datastore-metadata's `populate-catalog` workflow builds the catalog on every push to its
`main`, offline, with `all-genera.json` and the JBrowse report. Until it is merged, it runs
in a fork of datastore-metadata with the matching fork of this repository, and `<owner>`
below is that fork's owner. Each run publishes a release tagged with the build time and commit (for example
`catalog-20261224-154608-fdb4575`), marked as the repository's latest, and replaces the
release with the fixed tag `catalog`. Either URL gives the newest catalog:

```
https://github.com/<owner>/datastore-metadata/releases/download/catalog/catalog.json
https://github.com/<owner>/datastore-metadata/releases/latest/download/catalog.json
```

It builds without `--verify` so that one `datastore-metadata` commit always gives one
catalog: a probe that fails for any reason reads as "file absent" and would drop that file
from what gets published.

## The federated Genome Context Viewer

`populate-gcv` plans the sources of LIS's federated GCV, defined in
[`src/lis_autocontent/gcv.yml`](src/lis_autocontent/gcv.yml), as
[gcv-docker-compose](https://github.com/legumeinfo/gcv-docker-compose)'s `gcvctl` runs
them. One web app at `https://<domain>/` serves every source, each a Redis database with
its own API at `/api/<source>/`.

```
lis-autocontent populate-gcv --from_github ./datastore-metadata --out_dir ./gcv
```

`gcv.yml` names the gcv-docker-compose commit to build with (`template`), the viewer's
host (`domain`), how long Redis may take to read a database (`start_period`), and the
sources. Each source has a `name`, the `family` file its members load (and a
`family_base` when the database names the families otherwise), and its `members`:
annotation collections, loaded in order. A member given as `{path, rename_chromosomes:
true}` loads onto chromosomes named `gnmN.annM`, so that a second annotation of one
assembly gets distinct chromosomes. `--source` builds only the sources named, and
`--template` builds for another gcv-docker-compose tag or commit.

Each member loads three files its collections' CHECKSUMs list: the annotation's
`gene_models_main` GFF3, its one top-level family file of the source's family, and its
genome's `genome_main` `.fai`. A member that can't be loaded unambiguously from published
files stops the command, listing every problem, and nothing is written. Otherwise it
writes:

```
gcv/
  README.md                                    what each source loads, and how to deploy
  instances.yaml                               gcvctl's inventory entry for each source
  data/<source>/docker-entrypoint-initdb.d/
    10-load.sh                                 one redis_loader call per member, in order
    gcv_inputs.py                              the inputs redis_loader needs, made at load time
    inputs.expected                            the Data Store files the load reads, with md5s
```

`gcv_inputs.py` runs inside redis_loader's container, on the standard library alone. It
streams each file from the Data Store and writes what the Data Store doesn't publish: a
chromosome GFF3 from the genome's `.fai`, the GFF3's `gene` rows, and a family file keyed
by gene. Family files that list mRNAs, as the `legume.fam3` ones do, are rekeyed to each
mRNA's gene, since redis_loader matches families to gene IDs.

### What a database was built from

`inputs.expected` and the `inputs.loaded` a load writes beside it record what a source's
database is built from, in one form:

```
template 5658d6ab6ec6b5945e0aedb433648df5775ef859
load-script <sha256 of 10-load.sh>
gcv-inputs <sha256 of gcv_inputs.py>
<md5> <URL>                                    one line per Data Store file, by URL
```

In `inputs.expected`, each md5 is the one the file's CHECKSUM lists. As the load streams
each file, `gcv_inputs.py` takes the md5 of its bytes as served and adds it to
`inputs.loaded`. A load never fails for its record. When the Data Store serves the files
the CHECKSUMs describe, the two records are byte for byte the same. A file served before
the Data Store updates it, as happens when metadata lands first, shows in `inputs.loaded`
with its own md5.

So the sha256 of `inputs.loaded` identifies a database's inputs, and a source needs
building again when the sha256 of a new `inputs.expected` differs from it: a member, a
CHECKSUM, the load script, `gcv_inputs.py` or the template changed, or the last load
read a file the Data Store hadn't yet replaced. The record's form is a contract with
datastore-metadata's `build-gcv` workflow, which compares those digests and nothing else.

To deploy, merge `instances.yaml` into a gcv-docker-compose checkout's inventory, copy
`data/` into it, set `DOMAIN` in its `.env` to `gcv.yml`'s `domain`, and run
`./gcvctl load <source>` then `./gcvctl up`. The rendered `README.md` says the same and
lists each source.

### Published builds

datastore-metadata's `build-gcv` workflow plans the sources with `populate-gcv`, builds
each source's database with `gcvctl` in a job of its own, and publishes a release tagged
with the build time and commit (for example
`gcv-20261016-171712-9dbfcd7`). It holds the databases, `SHA256SUMS`, the load scripts
(`gcv-sources.tar.gz`) and `gcv-sources.yaml`, the sources' inventory entries. Each built
source's database is also the only asset of a release with the fixed tag `gcv-<source>`,
replaced whenever that source is built. `gcv-sources.yaml` points each built source at its
fixed release without a digest, and `gcvctl` (on gcv-docker-compose's `federated-portal`
branch) fetches the database again whenever the digest GitHub records for it changes.

Run by hand, the workflow builds the sources asked for, or all of them. On a push to
datastore-metadata's `main` that changes a CHECKSUM, it builds the sources whose
`inputs.expected` digest differs from the `inputs.loaded` digest their `gcv-<source>`
release records.

## JBrowse 2

`populate-jbrowse2` prints (`--cmds_only`) or runs the `jbrowse` commands that build
LIS's JBrowse 2 config in `--jbrowse_out`, planned offline from the checkout. The plan
keeps the names, URLs and grouping of the deployed config. `--taxa_list` (default
`../_data/taxon_list.yml`) restricts it to some genera; an empty value plans every genus
the checkout describes.

`populate-jekyll` adds JBrowse links to each strain's resources in the Jekyll site's
`species_resources.yml`, opening all-genera
(`https://all-genera.lis.ncgr.org/tools/jbrowse2`); `--jbrowse_url` overrides it.

## Jekyll, BLAST and DSCensor

`populate-jekyll`, `populate-blast` and `populate-dscensor` read the genera in
`--taxa_list` (`populate-dscensor` reads every genus by default) and write, respectively:

- `<collections_out>/<Genus>/genus_resources.yml`, `species_resources.yml` and
  `species_collections.yml` for the Jekyll site;
- a BLAST database per genome and protein set in `--blast_out`, each downloaded with
  `curl` into `makeblastdb`, or the commands alone with `--cmds_only`;
- a JSON node per file in `--nodes_out`, for DSCensor's neo4j database.

Besides the checkout, they request each genome's `.fai` from the Data Store and check
which protein files exist there. Give them a checkout: without one they fall back to the
Data Store's directory listings, whose relative links they don't recognize, and find no
collections. [`examples/`](examples/) has sample taxa lists and the output of every
command.

## Divbrowse

`populate-divbrowse` writes a [Divbrowse](https://github.com/legumeinfo/divbrowse)
`docker-compose.yml` with one service per diversity collection behind a Traefik proxy,
offline from the checkout:

```
lis-autocontent populate-divbrowse --from_github ./datastore-metadata \
    --collection Wm82.gnm4.div.Song_Hyten_2015 \
    --collection Wm82.gnm5.div.Song_Hyten_2015 \
    --collection Wm82.gnm6.div.Song_Hyten_2015 \
    --compose_out ../divbrowse/docker-compose.yml
```

Each service gets the collection's VCF, the `gene_models_main` GFF3 of its assembly's
annotation, and a `CHROM_PATTERN` built from the genome's `chromosome_prefix`. The `proxy`
service listens on `PROXY_PORT` (default 8080) and routes `http://<host>/<collection>/` to
each service by its `divbrowse.host` and `divbrowse.path` labels. Hosts are per genus, set
in [`src/lis_autocontent/divbrowse.yml`](src/lis_autocontent/divbrowse.yml): Glycine is
served from `divbrowse.soybase.org` and Arachis from `divbrowse.peanutbase.org`, and
`--host GENUS=HOSTNAME` adds or overrides one. Services start one at a time, each once the
previous one's healthcheck passes, so first-time setups (download and VCF-to-Zarr
conversion) never run at once and compete for memory. Every service also gets a
`COLLECTIONS` list of all the services in the file, which Divbrowse shows as a
"Collection:" dropdown filtered to the page's own host.

Write the file to the root of a divbrowse checkout: the services build from its
`Dockerfile`, and the proxy reads its `traefik/` configuration. Services are named
`divbrowse-<identifier>` in lowercase, because Docker image names must be lowercase; data
directories keep the identifier as-is.

Some collections are called against a combined reference: the peanut
`aradu1_araip1.gnm1` ones use the *A. duranensis* V14167 and *A. ipaensis* K30076 genomes,
concatenated. Their services get one GFF3 per genome, space-separated in `GFF3_URL`, which
needs a Divbrowse `setup.sh` that accepts several URLs, and a `CHROM_PATTERN` anchored to
both genomes' chromosomes. The metadata doesn't name a combined reference's genomes, so
`divbrowse.yml` lists them under `combined_references`.

A collection this format can't express stops the command with the reason, and nothing is
written: no VCF, or several with no single `.main` one; no linked genome assembly; more
than one annotation; a `chromosome_prefix` that isn't a single prefix; or a genus with no
host.
