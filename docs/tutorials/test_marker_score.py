import numpy as np
from marker_score import marker_score


def test_strong_specific_gene_ranks_first_and_weak_last():
    s = marker_score(np.array([1e-50, 1e-3, 1e-50, 0.5]), np.array([3.0, 3.0, 0.1, 0.0]),
                     np.array([0.9, 0.9, 0.9, 0.1]), np.array([0.1, 0.1, 0.8, 0.5]))
    assert s[0] == s.max() == 1.0
    assert s[3] == s.min() == 0.0
    assert s[0] > s[1] and s[0] > s[2]


def test_constant_input_scores_zero_not_nan():
    s = marker_score(np.full(3, 1e-5), np.ones(3), np.full(3, 0.5), np.full(3, 0.5))
    assert np.all(s == 0)
