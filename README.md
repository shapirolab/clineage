# CLineage

Database, web interface and analysis pipelines for cell lineage reconstruction
from somatic mutations in microsatellites (STRs). It tracks individuals,
samples, cells, plates, primers and sequencing runs, and turns FASTQs into
per-cell STR histograms, genotypes and SNP calls.

| Path | What |
|---|---|
| `sampling`, `wet_storage`, `lib_prep`, `primers`, `targeted_enrichment`, `genomes` | Lab and genome data models |
| `sequencing/runs` | Demultiplexing and merging of runs |
| `sequencing/analysis/full_msv` | Reads to STR histograms (PEAR, bowtie2) |
| `sequencing/analysis/adamiya` | The earlier histogram pipeline |
| `sequencing/analysis/snps` | SNP calls (bwa, bcftools) |
| `sequencing/calling` | Histograms to microsatellite genotypes |
| `sequencing/phylo` | Tree reconstruction and comparison |
| `linapp`, `accounts` | Web interface |
| `soap` | SOAP services for Matlab clients |
| `dojango`, `datable` | Trimmed copies of two abandoned UI packages |

Runs on Python 3.12, Django 5.2 and MariaDB 10.5 or newer (tested on 11.4).
MariaDB is required: the migrations contain stored procedures and triggers.

## Setup

```bash
conda env create -f environment.yml
conda activate clineage
./get_hg19 /path/to/chromosomes
```

Demultiplexing also needs Illumina's `bcl2fastq` on the `PATH`. Some wrappers in
`sequencing/phylo` need Matlab and scripts that are not in this repository.

Configure with environment variables, or override settings in
`clineage/local_settings.py` (ignored by git):

| Variable | Meaning |
|---|---|
| `MYSQL_HOST`, `MYSQL_PORT`, `MYSQL_DATABASE`, `MYSQL_USER`, `MYSQL_PASSWORD` | Database; the host may be a socket path |
| `CLINEAGE_SECRET_KEY` | Django secret key, required by the web server |
| `CLINEAGE_ALLOWED_HOSTS` | Comma separated host names |
| `CLINEAGE_CSRF_TRUSTED_ORIGINS` | Comma separated origins such as `https://host`, if behind an HTTPS proxy |
| `CLINEAGE_CHROMOSOMES_PATH` | Holds `Human/hg19/chrX.txt` and so on |
| `CLINEAGE_DATA_STORE` | Pipeline outputs |
| `CLINEAGE_DEBUG` | `1` for development |

```bash
python manage.py migrate
python manage.py createsuperuser
python manage.py runserver
```

### Docker

```bash
cd dockerization
cp .env.example .env    # and fill it in
docker compose up -d --build
docker compose exec web python manage.py createsuperuser
```

The site is on port 18000 and the dask dashboard on 127.0.0.1:18787.

## Running a pipeline

```python
from distributed import Client
from sequencing.analysis.full_msv.parallel_fmsv import run_parallel_split_alignments

client = Client("localhost:18786")
steps = run_parallel_split_alignments(client, sample_reads)
merged, parts, alignments, histograms, entries = list(steps)
```

Workers **and** the scheduler must load Django, so start both with
`--preload worker-setup.py`.

## Tests

```bash
pytest              # about 5 minutes
pytest --runslow    # plus the slowest ones
```

They need a MariaDB user that may create databases, and hg19 chromosomes 1, 4,
10, 21 and X in `CLINEAGE_CHROMOSOMES_PATH`.

## Upgrading an existing installation

Back up the database first: a MariaDB upgrade cannot be undone.

1. Shut the old MariaDB down cleanly, upgrade it to 10.5 or newer, and run
   `mariadb-upgrade`. For very old versions, dumping and reloading is safer.
2. Move `SECRET_KEY`, passwords and paths into the variables above.
3. `python manage.py migrate --plan`, then `python manage.py migrate`. The new
   migrations rename indexes and widen columns in Django's user tables; no large
   table is rebuilt.

Results that can differ from the previous version:

- **SNP calls.** `samtools mpileup` no longer writes VCF, so `bcftools mpileup` is
  used with its old settings. Read depth is unchanged. Where both mates of a pair
  cover a base, newer htslib picks differently which one to count, which changed
  0.6% of the allele calls (depth 5 or more) in one test sample.
- **STR histograms.** The code and tool parameters are unchanged, but bowtie2 and
  PEAR are whatever versions are installed, and close alignments can be
  sensitive to that. Do not mix versions within one analysis.
