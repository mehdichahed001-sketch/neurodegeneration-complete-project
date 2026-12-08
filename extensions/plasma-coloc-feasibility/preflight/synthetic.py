"""Synthetic-only conditioning and analytical coloc checks, with no study data path."""
import json
from pathlib import Path
import sys

import numpy as np
from scipy.special import logsumexp

from harmonize import join_for_ld, ld_alt_signs, normalize, register
from collections import Counter


def condition(z, se, ld, selection):
    r = ld[:, selection]
    rs = ld[np.ix_(selection, selection)]
    if not (np.isfinite(ld).all() and np.allclose(ld, ld.T) and np.allclose(ld.diagonal(), 1)
            and np.linalg.eigvalsh(ld).min() >= -1e-8):
        raise ValueError("Invalid LD")
    if not len(selection):
        return z.copy(), se.copy(), np.ones(len(z), dtype=bool)
    if np.linalg.cond(rs) > 1e5:
        raise ValueError("Ill-conditioned conditioning LD")
    residual = 1 - np.einsum("ij,ji->i", r, np.linalg.solve(rs, r.T))
    keep = residual >= .01
    keep[selection] = False
    adjusted_z = np.full(len(z), np.nan)
    adjusted_se = np.full(len(z), np.nan)
    adjusted_z[keep] = (z-r @ np.linalg.solve(rs, z[selection]))[keep]/np.sqrt(residual[keep])
    adjusted_se[keep] = se[keep]/np.sqrt(residual[keep])
    return adjusted_z, adjusted_se, keep


def log_abf(z, se, prior_sd):
    ratio = prior_sd**2/(se**2+prior_sd**2)
    return (np.log1p(-ratio)+ratio*np.square(z))/2


def posteriors(a, b, p12):
    if len(a) != len(b) or len(a) < 2:
        raise ValueError("Hypothesis comparison requires an aligned axis")
    # Sum products over distinct variants without cancellation when one dominates.
    prior = 1e-4
    distinct = logsumexp([x+logsumexp(np.delete(b,i)) for i,x in enumerate(a)])
    l = np.array([0, np.log(prior)+logsumexp(a), np.log(prior)+logsumexp(b),
                  2*np.log(prior)+distinct, np.log(p12)+logsumexp(a+b)])
    return np.exp(l-logsumexp(l))


def assay_targets(rows, reviewed):
    """One exact reviewed UniProt accession and one gene per eligible assay."""
    choices = {}
    for oid, gene, accession in rows:
        if reviewed.get(accession) == {gene}:
            choices.setdefault(gene, set()).add((oid, accession))
    return {gene: sorted(assays) for gene, assays in choices.items()}


def run():
    assert normalize("C","A",.3,.05,.20,"A")[0] == ("A","C",.3,.05,.20)
    assert normalize("A","C",-.3,.05,.80,"A")[0] == ("A","C",.3,.05,.19999999999999996)
    assert normalize("G","T",.3,.05,.20,"A",opposite_strand=True)[0] == ("A","C",.3,.05,.20)
    for row, reason in [(("T","A",.2,.1,.3,"A"),"palindromic"), (("C","CC",.2,.1,.3,"C"),"not_biallelic_snp"),
                        (("C","A",.2,.1,.001,"C"),"maf"), (("C","A",.2,.1,.3,"T"),"ref_mismatch"),
                        (("C","A",.2,0,.3,"C"),"invalid_effect")]:
        assert normalize(*row)[1] == reason
    key, alias, bad = ("1",1,"A","C"), (0.1,.2), (0.2,.2)
    seen, discarded, counts = {}, set(), Counter()
    for item in [alias,alias,bad]: register(seen,discarded,key,item,counts)
    assert not seen and discarded == {key} and counts == {"concordant_alias":1,"conflict_rows":2}
    keys = [("1", i, "A", "C") for i in range(101)]
    assert ld_alt_signs(keys[:2], [(keys[1], "A"), (keys[0], "C")]) == [(1,1),(0,-1)]
    a = dict.fromkeys(keys,.2)
    b = a | {keys[10]:.7}
    assert join_for_ld(a,b,keys,keys[0],keys[1])[1]
    assert not join_for_ld(a,b,keys,keys[0],keys[10])[1]
    assert assay_targets([("OID2","1","P1"),("OID1","1","P1"),("OID3","3","P3"),("OID4","4","P4")],
                         {"P1":{"1"},"P3":{"3","5"}}) == {"1":[("OID1","P1"),("OID2","P1")]}
    rng = np.random.default_rng(20261205)
    n, k = 600, 8
    x = rng.normal(size=(n,k))
    x[:,1] += .6*x[:,0]
    x[:,3] += .4*x[:,0]+.3*x[:,2]
    x = (x-x.mean(0))/x.std(0)
    y = .5*x[:,0] + .32*x[:,3] + rng.normal(size=n)
    y -= y.mean()
    ld = x.T @ x/n
    known_sigma = 1.3
    se = np.full(k,known_sigma/np.sqrt(n))
    z = (x.T @ y/n)/se
    zz, ss, keep = condition(z,se,ld,[0,2])
    for pos in np.where(keep)[0]:
        design = x[:,[0,2,pos]]
        beta = np.linalg.lstsq(design,y,rcond=None)[0][-1]
        direct_se = known_sigma*np.sqrt(np.linalg.inv(design.T@design)[-1,-1])
        np.testing.assert_allclose([zz[pos]*ss[pos],ss[pos]],[beta,direct_se],rtol=1e-12)
    try:
        condition(np.ones(3),np.ones(3),np.ones((3,3)),[0,1])
    except ValueError:
        pass
    else:
        raise AssertionError("Singular LD passed")
    xx = np.zeros(150)
    xx[15] = 10
    yy = np.roll(xx,33)
    a = log_abf(xx,np.full(150,.05),.20)
    b = log_abf(xx,np.full(150,.05),.15)
    c = log_abf(yy,np.full(150,.05),.15)
    p = [1e-5,1e-6,5e-5]
    same = [posteriors(a,b,prior) for prior in p]
    distinct = [posteriors(a,c,prior) for prior in p]
    assert all(v[4] >= .80 and v[4]/(v[3]+v[4]) >= .90 for v in same)
    assert all(v[3] >= .90 for v in distinct)
    order = rng.permutation(len(a))
    np.testing.assert_allclose(posteriors(a[order],b[order],p[0]),same[0],rtol=1e-12)
    return {"passed":True,"input":"synthetic_only","direct_refit_variants":int(keep.sum()),
            "same_signal_pp_h0_h4":[v.tolist() for v in same],
            "distinct_signals_pp_h0_h4":[v.tolist() for v in distinct],
            "priors_p12":p,"checks":["orientation","strand","exclusions","duplicate_conflicts",
                "LD_signed_order","shared_lead_gate","assay_mapping","direct_refit","singular_LD","signal_discrimination","permutation"]}


if __name__ == "__main__":
    dest = Path(sys.argv[1])
    dest.parent.mkdir(parents=True,exist_ok=True)
    dest.write_text(json.dumps(run(),sort_keys=True,indent=2)+"\n")
