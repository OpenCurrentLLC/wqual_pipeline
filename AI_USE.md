# Use of AI-assisted coding tools

Code in this repository — for data acquisition from the nine source archives and
for harmonization of the retrieved records — was drafted with AI assistance,
using Claude Code (Anthropic). The study design, data source selection,
harmonization and quality-control rules, analytical definitions, and
interpretation were determined by the authors. The harmonized database this
pipeline produces is checked downstream rather than within this repository: the
record cascade in the analysis repository recomputes the staged record counts
directly from the pre-cleaning database, mirroring the cleaning logic
independently, and agrees with the cleaned dataset used in the manuscript. The
authors take full responsibility for the content of this repository, including
all code and results.

This is the repository-level counterpart to the disclosure in the manuscript's
Methods section. The cleaning, analysis, and figure code lives in the
`global_ecoli` repository, which carries its own statement.
