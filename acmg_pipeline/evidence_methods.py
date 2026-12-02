"""Method tags a provider writes into an evidence record and a criterion reads back.

Each of these marks a record as an automated first pass (a default policy or a
derived prediction) rather than a curator's review. The provider stamps the tag;
criteria/pvs1.py compares against the same constant to add the matching review
caveat. They live here, below both layers, so criteria never import provider modules
and providers never import criteria.
"""

# providers/protein_region.py, field region_relevance_method: PVS1 NF04/NF06 answered
# from UniProt feature overlap.
UNIPROT_REGION_RELEVANCE_METHOD = "uniprot_feature_overlap"

# providers/splice_default.py, field method: the canonical splice donor/acceptor default
# assessment for PVS1 SP01/SP02.
SPLICE_DEFAULT_METHOD = "clingen_splicing_2023_canonical_default"

# providers/initiation.py, field alternative_transcript_method: PVS1 IC01 answered from
# Ensembl's alternative start positions.
INITIATION_IC01_METHOD = "ensembl_alternative_start_position"
