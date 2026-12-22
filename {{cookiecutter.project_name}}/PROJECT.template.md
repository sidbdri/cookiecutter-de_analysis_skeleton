# {{cookiecutter.project_name}}

Facts and decisions for this project. General rules are in `AGENTS.md`. Replace each `TODO`, and keep this file to about one page.

## Question and collaborators

- Scientific question: TODO
- Collaborators and contacts: TODO

## Design

- Species: {{ cookiecutter.species.split(' ')|join(', ') }}
- Groups and n: TODO ({{ cookiecutter.rnaseq_samples.split()|length }} samples at setup)
- Pairing: TODO
- Batch: TODO
- Sex: TODO

## Data and results

- Raw data: {% if cookiecutter.rnaseq_samples_dir %}`{{cookiecutter.rnaseq_samples_dir}}`{% else %}TODO{% endif %}
- Authoritative results (server and path): TODO
- Library: {{cookiecutter.data_type}}, {% if cookiecutter.paired_end_read == "yes" %}paired-end{% else %}single-end{% endif %}; strandedness TODO

Settings when the project was created (current values are in `snake_variables.py`):

- Reference: Ensembl {{cookiecutter.ensembl_version}}{% for s in cookiecutter.species.split(' ') %}, `{{ cookiecutter.gtf_files[s] }}`{% endfor %}; MSigDB {{cookiecutter.msigdb_version}}
- Tools: {% if cookiecutter.data_type == "rnaseq" %}STAR {{cookiecutter.star_version}}{% else %}Bowtie2 {{cookiecutter.bowtie2_version}}{% endif %}, Salmon {{cookiecutter.salmon_version}}, featureCounts {{cookiecutter.featurecounts_version}}, Picard {{cookiecutter.picard_version}}, FastQC {{cookiecutter.fastqc_version}}
- Sargasso: {{cookiecutter.sargasso}}{% if cookiecutter.sargasso == "yes" %} ({{cookiecutter.strategy}} strategy){% endif %}; qSVA: {{cookiecutter.qSVA}}

## Comparisons

| Comparison | Samples included | Why |
|---|---|---|
| TODO | TODO | TODO |

## Decisions

| Date | Decision | Reason |
|---|---|---|
| TODO | TODO | TODO |

## Known issues

One line each; put the detail in `docs/issues/`.

- TODO
