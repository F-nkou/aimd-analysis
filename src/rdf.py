import numpy as np
from MDAnalysis.analysis import rdf
from geometry import cell_volume

def compute_rdf(
    group1,
    group2,
    nbins=300,
    r_range=(0.0, 10.0),
    norm="rdf",
    exclusion_block=(1, 1),
    start=0, 
    stop=-1, 
    step=50,
    use_pbc=True,
):
    """
    Compute radial distribution fonction (or density / coordination number) between two AtomGroups using MDAnalysis InterRDF.
    
    Returns
    =======
    bins : np.ndarray
    values : np.ndarray
    """
    analysis = rdf.InterRDF(
        group1,
        group2,
        nbins=nbins,
        r_range=range,
        norm=norm,
        use_pbc=use_pbc,
        verbose=False,
        exclusion_block=exclusion_block,
    )
    analysis.run(start=start, stop=stop, step=step)

    if norm == "rdf":
        values = analysis.results.rdf
    elif norm == "density":
        values = analysis.results.rdf
    elif norm == "none":
        values = analysis.results.count
    else:
        raise ValueError(f"Unsupported norm='{norm}'. Use 'rdf', 'density', or 'none'.")
    return analysis.results.bins, values



def compute_coordination_number(
    bins,
    g_r,
    n_target_atoms,
    box,
    method="cumsum",
    divisor=1.0,
):
    """
    Compute cumulative coordination number N(r) from RDF bins and g(r).
    
    Parameters
    ==========
    bins : np.ndarray
        Radial distance bin centers in Å.
    g_r : np.ndarray
        Radial distribution function values (norm="rdf").
    n_target_atoms : int
        Number of atoms in the target/neighbor group (e.g. len(water_hydrogen)).
    box : array-like of shape (6,)
        MDAnalysis box dimensions [a, b, c, alpha, beta, gamma].
    method : {"cumsum", "trapezoid"}, optional
        Integration method for the running integral.
    divisor : float, optional
        Optional normalization factor (e.g. 2.0 if dividing per molecule).
    
    Returns
    =======
    cn : np.ndarray
        Cumulative coordination number N(r).
    """
    bins = np.asarray(bins, dtype=np.float64)
    g_r = np.asarray(g_r, dtype=np.float64)
    
    volume = cell_volume(box)
    if volume <= 0:
        raise ValueError(f"Invalid cell volume: {volume}")
    
    number_density = n_target_atoms / volume
    integrand = 4.0 * np.pi * number_density * g_r * (bins**2)
    
    if method == "cumsum":
        dr = bins[1] - bins[0]
        cn = np.cumsum(integrand * dr)
    elif method == "trapezoid":
        # SciPy >= 1.12 uses cumulative_trapezoid; np.trapezoid works on slices if needed
        from scipy.integrate import cumulative_trapezoid
        cn = cumulative_trapezoid(integrand, bins, initial=0.0)
    else:
        raise ValueError(f"Unsupported method='{method}. Use 'cumsum' or 'trapezoid'.")
    return cn / divisor