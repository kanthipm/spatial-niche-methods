"""Equal-resolution rule: bisection on the Leiden/Louvain resolution until the cluster count hits a target."""
import scanpy as sc


def cluster_to_target(adata, target_n, seed=0, method="leiden", key_added="cluster", neighbors_key=None,
                      res_lo=0.02, res_hi=5.0, max_iter=25, log=print):
    """Clusters `adata` (needs sc.pp.neighbors already run) at the resolution whose cluster count is closest to
    target_n. Returns (resolution, n_clusters); labels are left in adata.obs[key_added]."""
    fn = sc.tl.leiden if method == "leiden" else sc.tl.louvain
    kw = dict(random_state=seed, key_added=key_added)
    if neighbors_key:
        kw["neighbors_key"] = neighbors_key
    tried = {}

    def run(res):
        fn(adata, resolution=res, **kw)
        tried[res] = int(adata.obs[key_added].nunique())
        return tried[res]

    lo, hi = float(res_lo), float(res_hi)
    if run(lo) >= target_n:
        log(f"resolution search: {tried[lo]} clusters already at the lowest resolution {lo}")
        return lo, tried[lo]
    if run(hi) <= target_n:
        log(f"resolution search: {tried[hi]} clusters at the highest resolution {hi}")
        return hi, tried[hi]
    for _ in range(max_iter):
        mid = (lo * hi) ** 0.5
        n = run(mid)
        if n == target_n:
            log(f"resolution search: {n} clusters at resolution {mid:.4f}")
            return mid, n
        if n < target_n:
            lo = mid
        else:
            hi = mid
    best = min(tried, key=lambda r: (abs(tried[r] - target_n), r))
    n = run(best)
    log(f"resolution search: target {target_n} not hit exactly; closest {n} clusters at resolution {best:.4f}")
    return best, n
