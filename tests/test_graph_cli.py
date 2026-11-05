import subprocess
import pytest
from pathlib import Path

def test_scneighbors_cli():
    res = subprocess.run(["scNeighbors", "--help"], capture_output=True, text=True)
    assert res.returncode == 0
    assert "Compute kNN graph" in res.stdout

def test_scwnn_cli():
    res = subprocess.run(["scWNN", "--help"], capture_output=True, text=True)
    assert res.returncode == 0
    assert "Weighted Nearest Neighbor" in res.stdout

def test_sccluster_cli():
    res = subprocess.run(["scCluster", "--help"], capture_output=True, text=True)
    assert res.returncode == 0
    assert "Leiden clustering" in res.stdout

def test_sceval_cli():
    res = subprocess.run(["scEval", "--help"], capture_output=True, text=True)
    assert res.returncode == 0
    assert "Compute evaluation metrics" in res.stdout
