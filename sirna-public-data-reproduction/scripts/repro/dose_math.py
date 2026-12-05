import numpy as np
from scipy.optimize import least_squares


def response(p, dose):
    bottom, log_ec50, hill = p
    z = np.clip(hill * (np.log(dose) - log_ec50), -700, 700)
    return bottom + (1-bottom)/(1+np.exp(z))


def fit_response(dose, y):
    dose, y = np.asarray(dose), np.asarray(y)
    if len(dose) < 3 or not np.all(np.isfinite(y)) or not np.all(np.isfinite(dose) & (dose > 0)):
        raise ValueError('Dose fit requires at least three finite observations and positive doses')
    if len(np.unique(dose)) < 3:
        raise ValueError('Dose fit requires at least three distinct positive doses')
    best = None
    for h0 in [.5, 1., 2.]:
        fit = least_squares(lambda p: response(p,dose)-y, [.1,np.log(np.median(dose)),h0], bounds=([0,np.log(1e-5),.05],[1,np.log(1e5),8]), max_nfev=1500)
        if best is None or np.sum(fit.fun**2) < np.sum(best.fun**2):
            best = fit
    if not best.success:
        raise RuntimeError('Dose-response fit did not converge')
    return best.x


def absolute_ic50(p):
    bottom, log_ec50, hill = p
    if bottom >= .5:
        return None
    return float(np.exp(log_ec50) * (.5/(.5-bottom))**(1/hill))
