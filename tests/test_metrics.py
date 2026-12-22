import numpy as np
from maskedabstain.metrics import error_rates

def test_vme_me_and_coverage():
    y    = np.array([1, 1, 0, 0, 1])
    pred = np.array([0, 1, 1, 0, -1])   # R->S (VME), R->R, S->R (ME), S->S, abstain
    r = error_rates(y, pred)
    assert r["coverage"] == 0.8
    assert r["vme"] == 0.5 and r["me"] == 0.5
