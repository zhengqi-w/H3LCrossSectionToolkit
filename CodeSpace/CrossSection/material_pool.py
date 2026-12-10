"""Frozen, training-only pooling rule for the material grid."""

import numpy as np

from .direct_axes import MATERIAL, NQP, PT

TARGET = 80.


def neff(m):
    s, v = m[:,0], m[:,1]
    return np.divide(s*s, v, out=np.zeros_like(s, dtype=float), where=v > 0)


def pool_map(training):
    """Input: factor, moment, raw atom. Deletions/holdouts reuse this exact map."""
    r = MATERIAL.radius
    nr = len(r)-1
    tail = list(r).index(20.)
    mapping = []
    group = 0
    for qp in range(NQP):
        m = training[...,2*nr*qp:2*nr*(qp+1)]

        def adequate(lo, hi):
            return np.min(neff(m[...,2*lo:2*hi].sum(axis=-1))) >= TARGET

        # Only R >= 20 cm may merge. Work from the outside inward; retain
        # the first contiguous range with adequate full-ct statistics.
        outer = []
        hi = nr
        for lo in reversed(range(tail, nr)):
            if adequate(lo, hi):
                outer.append((lo, hi))
                hi = lo
        if hi > tail:
            if outer:
                outer[-1] = (tail, outer[-1][1])
            else:
                outer.append((tail, nr))
        for lo, hi in [(j,j+1) for j in range(tail)] + list(reversed(outer)):
            if hi == lo+1 and neff(m[...,2*lo:2*hi]).min() >= TARGET:
                mapping.extend([group,group+1])
                group += 2
            else:
                mapping.extend([group]*(2*(hi-lo)))
                group += 1
    return np.asarray(mapping, dtype=int)


def group_starts(mapping):
    return np.r_[0, np.flatnonzero(np.diff(mapping))+1]


def mapping_rows(mapping, train, counts):
    starts = group_starts(mapping)
    ends = np.r_[starts[1:],len(mapping)]
    grouped = np.add.reduceat(train, starts, axis=-1)
    gn = np.add.reduceat(counts, starts, axis=-1)
    atom_eff, group_eff = neff(train).min(axis=0), neff(grouped).min(axis=0)
    r = MATERIAL.radius
    nr = len(r)-1
    for atom, g in enumerate(mapping):
        qp, local = divmod(atom,2*nr)
        q, p = divmod(qp,len(PT)-1)
        j, half = divmod(local,2)
        lo, hi = (starts[g]//2)%nr, ((ends[g]-1)//2)%nr+1
        kind = "merged_R_full_ct" if hi-lo > 1 else "half_ct" if ends[g]-starts[g] == 1 else "full_ct"
        yield dict(atom=atom, group=int(g), charge=("matter","antimatter")[q], pt_lo=PT[p], pt_hi=PT[p+1],
                   r_lo=r[j], r_hi=r[j+1], ct_half=half, ct_split_cm=MATERIAL.split[p,j],
                   group_r_lo=r[lo], group_r_hi=r[hi], pooling=kind,
                   min_train_atom_neff=atom_eff[atom], min_train_group_neff=group_eff[g],
                   min_train_atom_entries=int(counts[:,atom].min()), min_train_group_entries=int(gn[:,g].min()),
                   group_meets_planning_target=bool(group_eff[g]>=TARGET))
