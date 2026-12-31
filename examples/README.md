# Examples

Every command reads a checkout of datastore-metadata, at `./datastore-metadata` unless
`--from_github` names another:

```
$ git clone https://github.com/legumeinfo/datastore-metadata.git
```

The taxa lists here choose the genera for the commands that take `--taxa_list`:
[`cicer.yml`](cicer.yml) (chickpea), [`glycine.yml`](glycine.yml) (soybean) and
[`arachis_cajanus_cicer.yml`](arachis_cajanus_cicer.yml) (peanut, pigeonpea and
chickpea). Only each entry's `genus` is read, so `glycine.yml`'s `species: max` selects
nothing narrower than *Glycine*.

The outputs below are from datastore-metadata's `main` on 2026-12-30.

## Build the catalog

The whole Data Store, offline, with no taxa list:

```
$ lis-autocontent populate-catalog --from_github ./datastore-metadata --catalog_out ./test_catalog/catalog.json

$ ls -1 test_catalog/
catalog.json
```

## Build GCV sources

Sources are chosen by their IDs in the packaged `gcv.yml`; without `--source`, every one:

```
$ lis-autocontent populate-gcv --from_github ./datastore-metadata --source cicer --out_dir ./test_gcv

$ find test_gcv -type f | sort
test_gcv/data/cicer/docker-entrypoint-initdb.d/10-load.sh
test_gcv/data/cicer/docker-entrypoint-initdb.d/gcv_inputs.py
test_gcv/data/cicer/docker-entrypoint-initdb.d/inputs.expected
test_gcv/instances.yaml
test_gcv/README.md
```

`test_gcv/README.md` says how to deploy them with gcv-docker-compose.

## Build a Divbrowse compose file

Diversity collections are chosen by identifier. *Glycine* and *Arachis* have hosts in the
packaged `divbrowse.yml`; give any other genus one with `--host GENUS=HOSTNAME`:

```
$ lis-autocontent populate-divbrowse --from_github ./datastore-metadata --collection Wm82.gnm4.div.Song_Hyten_2015 --compose_out ./test_divbrowse/docker-compose.yml

$ ls -1 test_divbrowse/
docker-compose.yml
```

## Generate JBrowse2 config

The commands below run the `jbrowse` CLI, which writes `test_jbrowse/config.json`. With
`--cmds_only` they are printed instead, one per line, to run or batch elsewhere:

```
$ lis-autocontent populate-jbrowse2 --from_github ./datastore-metadata --taxa_list ./examples/cicer.yml --jbrowse_out ./test_jbrowse --cmds_only > jbrowse_commands.sh

$ grep -c "add-assembly" jbrowse_commands.sh
6
$ grep -c "add-track" jbrowse_commands.sh
45
```

## Build Collections and Resources

```
$ lis-autocontent populate-jekyll --from_github ./datastore-metadata --taxa_list ./examples/cicer.yml --collections_out ./test_jekyll

$ ls -1 test_jekyll/
Cicer
$ ls -1 test_jekyll/Cicer/
genus_resources.yml
species_collections.yml
species_resources.yml
```

This command and the two below also request each genome's `.fai` from the Data Store and
check which protein files it serves.

## Build BLAST DBs

Each database is downloaded with `curl` and built with `makeblastdb`. With `--cmds_only`
the commands are printed instead:

```
$ lis-autocontent populate-blast --from_github ./datastore-metadata --taxa_list ./examples/cicer.yml --blast_out ./test_blast

$ ls -1 test_blast/ | grep -E "\.(ndb|pdb)$"
cicar.CDCFrontier.gnm1.ann1.protein.pdb
cicar.CDCFrontier.gnm1.ndb
cicar.CDCFrontier.gnm2.ann1.protein.pdb
cicar.CDCFrontier.gnm2.ann1.protein_primary.pdb
cicar.CDCFrontier.gnm2.ndb
cicar.CDCFrontier.gnm3.ann1.protein.pdb
cicar.CDCFrontier.gnm3.ndb
cicar.ICC4958.gnm2.ann1.protein.pdb
cicar.ICC4958.gnm2.ann1.protein_primary.pdb
cicar.ICC4958.gnm2.ndb
cicec.S2Drd065.gnm1.ann1.protein.pdb
cicec.S2Drd065.gnm1.ndb
cicre.Besev079.gnm1.ann1.protein.pdb
cicre.Besev079.gnm1.ndb
```

## Generate DSCensor Nodes

One JSON node per genome, annotation, protein set, alignment and expression sample. The
Jekyll YAML is written beside them, in `Cicer/`:

```
$ lis-autocontent populate-dscensor --from_github ./datastore-metadata --taxa_list ./examples/cicer.yml --nodes_out ./test_nodes

$ ls -1 test_nodes/ | grep -c "\.expr\."
37
$ ls -1 test_nodes/ | grep -v "\.expr\."
cicar.CDCFrontier.gnm1.ann1.json
cicar.CDCFrontier.gnm1.ann1.protein.json
cicar.CDCFrontier.gnm1.json
cicar.CDCFrontier.gnm2.ann1.json
cicar.CDCFrontier.gnm2.ann1.protein.json
cicar.CDCFrontier.gnm2.ann1.protein_primary.json
cicar.CDCFrontier.gnm2.json
cicar.CDCFrontier.gnm3.ann1.json
cicar.CDCFrontier.gnm3.ann1.protein.json
cicar.CDCFrontier.gnm3.json
cicar.CDCFrontier.gnm3.x.cicec.S2Drd065.gnm1.PXV3.minimap2.paf.gz.json
cicar.CDCFrontier.gnm3.x.cicre.Besev079.gnm1.PXV3.minimap2.paf.gz.json
cicar.ICC4958.gnm2.ann1.json
cicar.ICC4958.gnm2.ann1.protein.json
cicar.ICC4958.gnm2.ann1.protein_primary.json
cicar.ICC4958.gnm2.json
cicec.S2Drd065.gnm1.ann1.json
cicec.S2Drd065.gnm1.ann1.protein.json
cicec.S2Drd065.gnm1.json
Cicer
cicre.Besev079.gnm1.ann1.json
cicre.Besev079.gnm1.ann1.protein.json
cicre.Besev079.gnm1.json
```
