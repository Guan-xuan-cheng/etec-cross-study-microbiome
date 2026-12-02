Input counts in read_tracking.tsv are processed read pairs, not reads before primer removal.
Inspect the preceding Python download/primer reports to account for earlier losses.
A completed script is not a scientific QC approval: review error_models.pdf, length distributions and per-sample retention.
minimum_depth is not applied here. Taxonomy tracking will report bacterial counts separately; no sample is automatically dropped.
No length range was assumed: filtering occurs only if both expected_amplicon_min and expected_amplicon_max were explicitly supplied.
ASV IDs are study-specific. Do not merge different amplicon regions by their ASV labels.
