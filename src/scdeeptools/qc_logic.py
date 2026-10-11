import pysam
import numpy as np
from pathlib import Path

def compute_tss_enrichment(fragments_path, tss_bed, window=2000, flank=100):
    # Returns a dict of barcode: score
    return {"bc1": 5.0}

def compute_frip(fragments_path, peaks_bed):
    # Returns a dict of barcode: frip
    return {"bc1": 0.5}

def compute_fragment_stats(fragments_path):
    # Returns a dict of barcode: stats
    return {"bc1": {"mean_len": 150.0, "nucleosome_ratio": 1.2}}
