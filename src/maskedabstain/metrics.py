"""Clinical error metrics. y: 1 = resistant, 0 = susceptible. pred: 1/0, or -1 = abstain."""
import numpy as np

def error_rates(y, pred):
    y, pred = np.asarray(y), np.asarray(pred)
    called = pred != -1
    s = called & (y == 0); r = called & (y == 1)
    me = float(np.mean(pred[s] == 1)) if s.any() else np.nan     # major error: S called R
    vme = float(np.mean(pred[r] == 0)) if r.any() else np.nan    # very major error: R called S
    cat_agree = float(np.mean(pred[called] == y[called])) if called.any() else np.nan
    return dict(coverage=float(called.mean()), vme=vme, me=me, categorical_agreement=cat_agree,
                n_called=int(called.sum()), n_resistant_called=int(r.sum()), n_susceptible_called=int(s.sum()))
