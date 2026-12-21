import numpy as np
from geometry import pairwise_distances


def classify_species(
    u,
    oxygen,
    hydrogen,
    carbon,
    box=None,
    oc_cutoff=1.6,
    ch_cutoff=1.3,
    glycol_oh_cutoff=1.2,
    water_oh_cutoff=1.6,
    oo_cutoff=1.6,
    peroxo_oh_cutoff=1.2,
):
    """
    Classify oxygen and hydrogen species for the current trajectory frame.

    Parameters
    ==========
    u: MDAnalysis.Universe
       The Universe (used for indexing u.atoms and default box dimensions).
       oxygen, hydrogen, carbon: MDAnalysis.AtomGroup
           Atom groups for O, H, and C in the current frame.
       box: array-like of shape (6,), optional
           [a, b, c, alpha, beta, gamma]. Defaults to u.dimensions.

    Returns
    =======
    dict
        Dictionary mapping species names to AtomGroups or index-pair lists.
    """
    if box is None:
        box = u.dimensions

    # 1. Glycol-related O and H
    d_oc = pairwise_distances(oxygen.positions, carbon.positions, box)
    glycol_oxygen = oxygen[np.any(d_oc < oc_cutoff, axis=1)]

    d_hc = pairwise_distances(hydrogen.positions, carbon.positions, box)
    c_bonded_h = hydrogen[np.any(d_hc <= ch_cutoff, axis=1)]

    if len(glycol_oxygen) > 0:
        d_h_glycol_o = pairwise_distances(hydrogen.positions, glycol_oxygen.positions, box)
        o_bonded_h = hydrogen[np.any(d_h_glycol_o <= glycol_oh_cutoff, axis=1)]
    else:
        o_bonded_h = u.atoms[[]]

    glycol_hydrogen = (c_bonded_h + o_bonded_h).unique

    # 2. Remaining (non-glycol) oxygens -> water, hydroxyl,O2, H2O2
    other_oxygen = oxygen[~np.isin(oxygen.indices, glycol_oxygen.indices)]

    water_o_idx, water_h_idx = [], []
    hydroxyl_o_idx, hydroxyl_h_idx = [], []
    o2_pairs, h2o2_pairs = [], []

    if len(other_oxygen) > 0:
        # shape: (n_H, n_other_O)
        d_h_other_o = pairwise_distances(hydrogen.positions, other_oxygen.positions, box)
        d_oo = pairwise_distances(other_oxygen.positions, other_oxygen.positions, box)

        for j, ox in enumerate(other_oxygen):
            nearby_h = hydrogen[d_h_other_o[:, j] <= water_oh_cutoff]

            if len(nearby_h) == 2:
                water_o_idx.append(ox.index)
                water_h_idx.extend(nearby_h.indices.tolist())
                
            elif len(nearby_h) == 1:
                hydroxyl_o_idx.append(ox.index)
                hydroxyl_h_idx.extend(nearby_h.indices.tolist())
                
            else:
                close_mask = d_oo[j] <= oo_cutoff
                for k, partner_ox in enumerate(other_oxygen[close_mask]):
                    if partner_ox.index <= ox.index:
                        continue
                        
                    d_h1 = pairwise_distances(u.atoms[[ox.index]].positions, hydrogen.positions, box)[0]
                    d_h2 = pairwise_distances(u.atoms[[partner_ox.index]].positions, hydrogen.positions, box)[0]
                    n_h1 = np.sum(d_h1 <= peroxo_oh_cutoff)
                    n_h2 = np.sum(d_h2 <= peroxo_oh_cutoff)
                    
                    if n_h1 == 0 and n_h2 == 0:
                        o2_pairs.append((ox.index, partner_ox.index))
                    elif n_h1 == 1 and n_h2 == 1:
                        h2o2_pairs.append((ox.index, partner_ox.index))

    water_oxygen = u.atoms[water_o_idx]
    water_hydrogen = u.atoms[water_h_idx]
    hydroxyl_oxygen = u.atoms[hydroxyl_o_idx]
    hydroxyl_hydrogen = u.atoms[hydroxyl_h_idx]

    # 3. Surface hydrogens: any H not in glycol, water, or hydroxyl
    assigned_h = np.concatenate([
        glycol_hydrogen.indices,
        water_hydrogen.indices,
        hydroxyl_hydrogen.indices,
    ])
    surface_hydrogen = hydrogen[~np.isin(hydrogen.indices, assigned_h)]

    return {
        "glycol_oxygen": glycol_oxygen,
        "glycol_hydrogen": glycol_hydrogen,
        "water_oxygen": water_oxygen,
        "water_hydrogen": water_hydrogen,
        "hydroxyl_oxygen": hydroxyl_oxygen,
        "hydroxyl_hydrogen": hydroxyl_hydrogen,
        "surface_hydrogen": surface_hydrogen,
        "o2_pairs": o2_pairs,
        "h2o2_pairs": h2o2_pairs,
    }
