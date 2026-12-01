"""Exact nonnegative conditional mixtures for fixed right-ascension group totals."""
import numpy as np
from scipy.special import xlogy


def conditional_ra(background, signal, strength):
    """Right-ascension probabilities with a uniform positive background per group."""
    b=np.asarray(background,dtype=float)
    s=np.asarray(signal,dtype=float)
    if s.ndim!=2 or b.shape!=s.shape[:1] or np.any(b<=0) or np.any(s<0) or strength<0:
        raise ValueError("Expected positive background totals and nonnegative signal")
    return (b[:,None]/s.shape[1]+strength*s)/(b+strength*s.sum(axis=1))[:,None]


def conditional_kl(background, first, second, strength):
    p=conditional_ra(background,first,strength)
    q=conditional_ra(background,second,strength)
    return float(np.sum(np.asarray(background)*np.sum(xlogy(p,p/q),axis=1)))


def multinomial_injection(rng, totals, probability, draws):
    """Simulate RA allocations that preserve each observed group size exactly."""
    counts=np.array([rng.multinomial(int(n),p,size=draws) for n,p in zip(totals,probability)])
    return np.moveaxis(counts,0,1)
