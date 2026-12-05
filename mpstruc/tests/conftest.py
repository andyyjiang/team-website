import os

# Tests never call PubMed (field_rules.apply): drafts keep the PDB's citation unless a test
# passes its own records.
os.environ.setdefault("MPSTRUC_PUBMED", "0")
