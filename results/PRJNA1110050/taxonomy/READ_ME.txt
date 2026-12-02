genus_counts.tsv: first column genus_id, remaining columns sample_id; counts are unrarefied integers.
genus_id includes the complete assigned lineage and database version, so unidentified labels are not merged into one fake genus.
Only explicitly assigned Bacteria without explicit organelle labels enter bacterial tables. This is the prespecified target for this project, not a universal rule for microbiome studies.
Bacterial ASVs without a usable genus label are retained separately with their ASV IDs and full parent taxonomy. They are excluded from genus_counts.tsv.
genus_relative_to_total_bacterial.tsv uses all retained bacterial reads as denominator. Columns can sum to less than one because unassigned bacterial genera are not hidden or renormalized away.
minimum_depth flags use total_bacterial_reads. This script does not remove samples; review and document exclusions before downstream modelling.
The training file MD5 and official distribution were: 41f1d231ce5079b88f4c01742c288ba9 SILVA_archive_2025
No species calls, absolute-abundance inference or clinical/barrier predictions are performed.
