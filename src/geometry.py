import numpy as np
from MDAnalysis.lib.distances import distance_array, minimize_vectors



def format_box(box):
    """ 
    Convert a 6-element [a, b, c, alpha, beta, gamma] box to a float32 array.
    """
    arr = np.asarray(box, dtype=np.float32)
    if arr.shape != (6,):
        raise ValueError(f"Expected box with 6 values [a, b, c, alpha, beta, gamma], got shape {arr.shape}")
    return arr
    

def pairwise_distances(pos1, pos2, box):
    """
    Compute minimum image distances between two (N, 3) and (M, 3) coordinate arrays.
    """
    p1 = np.asarray(pos1, dtype=np.float32)
    p2 = np.asarray(pos2, dtype=np.float32)
    b = format_box(box)
    return distance_array(p1, p2, box=b)
    

def wrapped_vectors(vectors, box):
    """
    Apply minimum image PBC wrapping to displacement vectors of shape (..., 3).
    """
    vec = np.asarray(vectors, dtype=np.float32)
    if vec.shape[-1] != 3:
        raise ValueError(f"Expected last dimension 3, got shape {vec.shape}")
    orig_shape = vec.shape
    b = format_box(box)
    wrapped = minimize_vectors(vec.reshape(-1, 3), box=b)
    return wrapped.reshape(orig_shape)

def cell_volume(box):
    """
    Compute cell volume in A^3 from [a, b, c, alpha, beta, gamma], angles in degrees.
    """
    a, b, c, alpha, beta, gamma = np.asarray(box, dtype=np.float64)
    ca = np.cos(np.deg2rad(alpha))
    cb = np.cos(np.deg2rad(beta))
    cg = np.cos(np.deg2rad(gamma))
    term = 1.0 - ca **2 - cb**2 - cg**2 + 2.0 * ca * cb * cg
    return a * b * c * np.sqrt(max(term, 0.0))