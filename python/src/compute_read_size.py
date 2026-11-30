import pandas as pd
import numpy as np
from .probability_functions import gamma_size
def size_dist_ratio_update_verif(
  
    mu: int, sigma=0, k=1000, q=0.99, roi_count=7, roi_length=500, m=100, ref_size=0,genome_size=4.6*10**6
):
    """
    This function takes as input a mean size for the reads and ouputs ratio of kmers
    from the ROI or the optimal Ref with regard to total amount kmers present in 1 single genome
    This was created to verify certain calculation before the publication
    Mainly the goal was to correct the calculation of the kmers 
    """
    if sigma == 0:
        sigma_sizes = mu + mu * 0.05
    else:
        sigma_sizes= sigma
    raw_reads_len = gamma_size(mu, sigma_sizes, k)
    e = 500
  
    raw_reads_len[raw_reads_len<e] = e + 1
    total_kmers = np.int64(genome_size) - raw_reads_len+1
    if ref_size == 0:
        _roi_size_optimal = (
            2 * np.quantile(raw_reads_len, q) - roi_length
        )  # full region for a full refere
        print(
            f"The optimal Reference size is {int(_roi_size_optimal)} for average read size {mu}"
        )
    else:
        _roi_size_optimal = ref_size

    roi_extended_length =  (
        _roi_size_optimal + 2*(raw_reads_len - m) ## Corrected
    )  ## Kmers mapping to the chosen reference (Default: optimal size)
    roi_kmers = roi_count*(roi_extended_length - raw_reads_len + 1) 


    ## Kmers mapping to the ROI alone by a minimum of m bp
    roi_alone_extended_length = (roi_length + 2*(raw_reads_len - m))

    # ratio of kmers containing the ROI
    roi_kmers_alone = roi_count*(roi_alone_extended_length - raw_reads_len + 1)
    roi_ratio_alone = roi_kmers_alone / total_kmers

    ratio_roiandoptimal_ref = (
        roi_kmers_alone / roi_kmers
    )  # ratio of reads containing the full ROI out of the reads falling into the optimal ref
 
    non_roi_kmers = total_kmers - roi_kmers
    ratio_opt_ref_kmers = (
        roi_kmers / total_kmers
    )  # optimal ref accepting ratio

    return (
        ratio_opt_ref_kmers,
        raw_reads_len,
        ratio_roiandoptimal_ref,
        _roi_size_optimal,
        roi_ratio_alone,
    )

def size_dist_ratio_gen(
    mu: int, sigma=0, k=1000, q=0.99, roi_count=7, roi_length=500, m=100, ref_size=0,genome_size=4_600_000
):
    """
    This function takes as input a mean size for the reads and ouputs ratio of kmers
    from the ROI or the optimal Ref with regard to total amount kmers present in 1 single genome

    """
    if sigma == 0:
        sigma_sizes = mu + mu * 0.05
    else:
        sigma_sizes= sigma
    raw_reads_len = gamma_size(mu, sigma_sizes, k)
    return size_dist_ratio_from_array_update(size=raw_reads_len,k=k,q=q,roi_count=roi_count,roi_length=roi_length,m=m,ref_size=ref_size,genome_size=genome_size)
    # total_kmers = np.int32(genome_size) - raw_reads_len+1
    # if ref_size == 0:
    #     _roi_size_optimal = (
    #         2 * np.quantile(raw_reads_len, q) - roi_length
    #     )  # full region for a full refere
    #     print(
    #         f"The optimal Reference size is {int(_roi_size_optimal)} for average read size {mu}"
    #     )
    # else:
    #     _roi_size_optimal = ref_size

    # roi_kmers = roi_count * (
    #     _roi_size_optimal + raw_reads_len - 2 * m
    # )  ## Kmers mapping to the chosen reference (Default: optimal size)


    # _e = 500  # detection window
    # #Mask 
    # raw_reads_len_alt_mask = raw_reads_len > (_roi_size_optimal - (2 * _e))

    # print(f'{(raw_reads_len_alt_mask.sum())} reads are longer than the optimal size')
    # roi_kmers[raw_reads_len_alt_mask] = roi_count * (
    #     2 * (_e + _roi_size_optimal - 2 * 100)
    # )
    # ## Kmers mapping to the ROI alone by a minimum of m bp
    # roi_kmers_alone = roi_count * (roi_length + raw_reads_len - (2 * m))

    # # ratio of kmers containing the ROI
    # roi_ratio_alone = roi_kmers_alone / total_kmers

    # ratio_roiandoptimal_ref = (
    #     roi_kmers_alone / roi_kmers
    # )  # ratio of reads containing the full ROI out of the reads falling into the optimal ref
    # ratio_roiandoptimal_ref[raw_reads_len_alt_mask] = 0 #TODO verify this effect on the result
    # # print(f'{raw_reads_len_alt_mask.shape[0] }')
    # # raw_reads_len_alt_mask
    # non_roi_kmers = total_kmers - roi_kmers
    # ratio_opt_ref_kmers = (
    #     roi_kmers / total_kmers
    # )  # optimal ref accepting ratio

    # return (
    #     ratio_opt_ref_kmers,
    #     raw_reads_len,
    #     ratio_roiandoptimal_ref,
    #     _roi_size_optimal,
    #     roi_ratio_alone,
    # )

def size_dist_ratio_from_file(
    file: str, k=1000, q=0.99, roi_count=7, roi_length=500, m=100, ref_size=0
):
    """
    This function takes as input a mean size for the reads and ouputs ratio of kmers
    from the ROI or the optimal Ref with regard to total amount kmers present in 1 single genome

    """

    raw_reads_len = pd.read_csv(file, sep="\t", header=None)
    raw_reads_len = raw_reads_len.iloc[:, 1]
    raw_reads_len = raw_reads_len.to_numpy()[:k]

    return size_dist_ratio_from_array_update(size=raw_reads_len,k=k,q=q,roi_count=roi_count,roi_length=roi_length,m=m,ref_size=ref_size)


def size_dist_ratio_from_array_update(
    size, k=1000, q=0.99, roi_count=7,_e = 500, roi_length=500, m=100, ref_size=0,genome_size=4_600_000
):
    """
    This function takes as input a mean size for the reads and ouputs ratio of kmers
    from the ROI or the optimal Ref with regard to total amount kmers present in 1 single genome

    """
    
    raw_reads_len = size
    mask_small_reads = raw_reads_len < _e
    raw_reads_len[mask_small_reads] = 500 + 1
    total_kmers = np.int64(genome_size) - raw_reads_len + 1
    if ref_size == 0:
        _roi_size_optimal = (
            2 * np.quantile(raw_reads_len, q) - roi_length
        )  # full region for a full refere
    else:
        _roi_size_optimal = ref_size


    roi_kmers = roi_count * (
        _roi_size_optimal + raw_reads_len - 2 * m
    )  ## Kmers mapping to the chosen reference (Default: optimal size)
    print(f'Total size of the references is {roi_count*_roi_size_optimal:.2f} ratio when compared to genome size: {(roi_count*_roi_size_optimal)/genome_size:.3f}')
    #condition for reads longer than s-2e where s is the size of ref and *e* is the distance of detection (500bp)
    _e = 500
    raw_reads_len_alt_mask = raw_reads_len > (_roi_size_optimal + (2 * _e))
    roi_kmers[raw_reads_len_alt_mask] = roi_count * (
        2 * (_e + _roi_size_optimal - 2 * m)
    )

    ## Kmers mapping to the ROI alone
    roi_kmers_alone = roi_count * (roi_length + raw_reads_len - (2 * m))

    # TODO fix the ratio that shoot over 1 when the size of the Ref decreases
    roi_ratio_alone = roi_kmers_alone / total_kmers

    ratio_roiandoptimal_ref = (
        roi_kmers_alone / roi_kmers
    )  # ratio of reads containing the full ROI out of the reads falling into the optimal ref
    # ratio_roiandoptimal_ref[raw_reads_len_alt_mask] = 0

    ratio_roiandoptimal_ref[ratio_roiandoptimal_ref<0] = 0
    ratio_roiandoptimal_ref[ratio_roiandoptimal_ref>1] = 1

    non_roi_kmers = total_kmers - roi_kmers
    ratio_opt_ref_kmers = (
        roi_kmers / total_kmers
    )  # optimal ref accepting ratio
    ## Correction for ratios above one that should be one
    ratio_opt_ref_kmers[ratio_opt_ref_kmers>1] = 1
    print(f'*Final Values*:\n1.Ratio of a read mapping to the extended reference: {np.mean(ratio_opt_ref_kmers):.4f} sd:{np.std(ratio_opt_ref_kmers):.4f}\n2.Average read length: {np.mean(raw_reads_len):.2f} sd {np.std(raw_reads_len):.2f}\n3.Mean ratio of reads mapping to the extended ref that also map to the ROI: {np.mean(ratio_roiandoptimal_ref):.2f}\n4.Optimal size of the reference (total length):{_roi_size_optimal}\n5.Average ratio of a read mapping to the ROI alone: {np.mean(roi_ratio_alone):.4f} sd: {np.std(roi_ratio_alone):.4f}')
    return (
        ratio_opt_ref_kmers,
        raw_reads_len,
        ratio_roiandoptimal_ref,
        _roi_size_optimal,
        roi_ratio_alone,
    )


def fastq_read_lengths(path, max_reads=None):
    """Parse a (possibly gzipped) FASTQ file and return an int64 array of read lengths
    (the length of each sequence line). Reads are 4-line records; the sequence is line 2."""
    import gzip
    _opener = gzip.open if str(path).endswith(".gz") else open
    _lens = []
    with _opener(path, "rb") as _f:
        for _i, _line in enumerate(_f):
            if _i % 4 == 1:  # sequence line
                _lens.append(len(_line.rstrip(b"\n")))
                if max_reads is not None and len(_lens) >= max_reads:
                    break
    return np.asarray(_lens, dtype=np.int64)


def size_dist_ratio_from_fastq(
    path, q=0.99, roi_count=7, roi_length=500, m=100, ref_size=0,
    genome_size=4_600_000, k=500, seed=34
):
    """Like size_dist_ratio_gen, but the read-length distribution is the empirical one from a
    FASTQ file (a seeded, without-replacement subsample of `k` reads) instead of a gamma
    simulation. Returns the same 5-tuple as size_dist_ratio_from_array_update, so it is a
    drop-in replacement for size_dist_ratio_gen in the model."""
    _lens = fastq_read_lengths(path)
    if len(_lens) < k:
        k = int(len(_lens))
    _rng = np.random.default_rng(seed=seed)
    _sub = _rng.choice(_lens, size=k, replace=False)
    return size_dist_ratio_from_array_update(
        size=_sub, k=k, q=q, roi_count=roi_count, roi_length=roi_length,
        m=m, ref_size=ref_size, genome_size=genome_size
    )
