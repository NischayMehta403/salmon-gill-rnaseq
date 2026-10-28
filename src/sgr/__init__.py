"""sgr: reproducible tooling for the Atlantic salmon gill RNA-seq feasibility project.

Modules
-------
httprange          HTTP range-request file access and S3 bucket listing (anonymous, read-only).
sra_cloud_metadata Scan NCBI's SRA cloud metadata snapshot (s3://sra-pub-metadata-us-east-1).
inventory          Build run- and project-level gill RNA-seq candidate inventories.
blastdb            Extract one taxon's sequences from an NCBI BLAST v5 database over HTTP.
screening          Apply the documented dataset-screening rubric.
standardize        Controlled-vocabulary metadata standardisation.
"""

__version__ = "0.1.0"
