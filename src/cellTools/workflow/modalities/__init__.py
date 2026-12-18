"""The modalities cellStudio can analyse. Importing this package registers every profile."""
from cellTools.workflow.modalities import rna, atac, multiome  # noqa: F401, I001  (rna first: it is the landing picker's first choice)
