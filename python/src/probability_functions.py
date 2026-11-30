import numpy as np
import pandas as pd
import scipy.stats as stats

def sample_beta_distribution(
    alpha: float, beta: float, size: int = 1000
) -> np.ndarray:
    return np.random.beta(alpha, beta, size)

def gamma_size(mu, sigma, n: int, seed: int = 34,verbose=False):
    """
    Wrapper function to create gamma distributed reads with
    mu and sigma and n(how many samples) as a an input, if the sigma is not given
    it is approximated from the Mean by adding 0.05*MU to obtain the sigma, based on empirical observations
    that yields a distribution that is long tailed (right skewed)
    """
    rng = np.random.default_rng(seed=seed)
    if sigma == 0:
        sigma = mu + mu * 0.05

    # raw_reads_len = gamma_size(mu, sigma_sizes, k)
    a_gen = (mu / sigma) ** 2
    b_gen = mu / sigma**2
    if verbose:
      print(f"The corresponding shape(alpha) value is {a_gen}\nThe corresponding scale(beta) value is {b_gen}")

    return np.int64(rng.gamma(shape=a_gen, scale=1 / b_gen, size=n))

def calculate_confidence_interval(
    data: list[float], confidence_level: float = 0.95
) -> tuple[float, float]:
    n = len(data)
    mean = np.mean(data)
    std_err = np.std(data, ddof=1) / np.sqrt(n)
    t_value = stats.gamma.ppf((1 + confidence_level) / 2)
    # stats.gamma.ppf((1))
    margin_of_error = t_value * std_err
    lower_bound = mean - margin_of_error
    upper_bound = mean + margin_of_error
    return lower_bound, upper_bound
def size_dist_ratio_from_array_update(
    size, k=1000, q=0.99, roi_count=7, roi_length=500, m=100, ref_size=0,genome_size=4_600_000,seed = 123,
):
    """
    This function takes as input a mean size for the reads and ouputs ratio of kmers
    from the ROI or the optimal Ref with regard to total amount kmers present in 1 single genome

    """
    if np.mean(size) < roi_length:
      raise ValueError("mean size of the read is lower than the ROI length")
      

    _e = 500
    raw_reads_len = size
    mask_small_reads = raw_reads_len < _e

    raw_reads_len = raw_reads_len[mask_small_reads]
    total_kmers = np.int32(genome_size) - raw_reads_len + 1
    if ref_size == 0:
        _roi_size_optimal = (
            2 * np.quantile(raw_reads_len, q) + roi_length
        )  # full region for a full refere
    else:
        if ref_size <= roi_length:
            print(f'Reference size {ref_size} must be larger than the ROI length {roi_length}')
            raise ValueError
        
        _roi_size_optimal = 2*ref_size+roi_length
    

    roi_kmers = roi_count * (
        _roi_size_optimal + raw_reads_len - 2 * m
    )  ## Kmers mapping to the chosen reference (Default: optimal size)
    print(f'Total size of the references is {roi_count*_roi_size_optimal:.2f} ratio when compared to genome size: {(roi_count*_roi_size_optimal)/genome_size:.3f}')
    #condition for reads longer than s-2e where s is the size of ref and *e* is the distance of detection (500bp)
    raw_reads_len_alt_mask = raw_reads_len > (_roi_size_optimal - (2 * _e))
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
    print(f'{len(ratio_roiandoptimal_ref<0)} are set to 0')
    ratio_roiandoptimal_ref[ratio_roiandoptimal_ref>1] = 1
    print(f'{len(ratio_roiandoptimal_ref>1)} are set to 1')

    non_roi_kmers = total_kmers - roi_kmers
    ratio_opt_ref_kmers = (
        roi_kmers / total_kmers
    )  # optimal ref accepting ratio
    ## Correction for ratios above one that should be one
    ratio_opt_ref_kmers[ratio_opt_ref_kmers>1] = 1
    print(f'*Final Values*:\n1.Ratio of a read mapping to the extended reference: {np.mean(ratio_opt_ref_kmers):.4f} sd:{np.std(ratio_opt_ref_kmers):.4f}\n2.Average read length: {np.mean(raw_reads_len):.2f} sd {np.std(raw_reads_len):.2f}\n3.Ratio of reads mapping to the extended ref that also map to the ROI: {np.mean(ratio_roiandoptimal_ref):.2f}\n4.Optimal size of the reference (total length):{_roi_size_optimal}\n5.Average ratio of a read mapping to the ROI alone: {np.mean(roi_ratio_alone):.4f} sd: {np.std(roi_ratio_alone):.4f}')
    return (
        ratio_opt_ref_kmers,
        raw_reads_len,
        ratio_roiandoptimal_ref,
        _roi_size_optimal,
        roi_ratio_alone,
    )
def size_dist_ratio_update(
    mu: int, sigma=0, k=1000, q=0.99, roi_count=7, roi_length=500, m=100, ref_size=0,genome_size=4_600_000,seed=123
):
    """
    This function takes as input a mean size for the reads and ouputs ratio of kmers
    from the ROI or the optimal Ref with regard to total amount kmers present in 1 single genome

    """
    if sigma == 0:
        sigma_sizes = mu + mu * 0.05
    else:
        sigma_sizes= sigma
    raw_reads_len = gamma_size(mu, sigma_sizes, k,seed = seed)
    return size_dist_ratio_from_array_update(raw_reads_len,k=k,q=q,roi_count=roi_count,roi_length=roi_length,m=m,ref_size=ref_size,genome_size=genome_size,seed=seed)
  
  
    # total_kmers = np.int32(genome_size) - raw_reads_len+1
    # if ref_size == 0:
    #     _roi_size_optimal = max(roi_length,
    #         2 * np.quantile(raw_reads_len, q) - roi_length
    #     )  # full region for a full refere
    #     print(
    #         f"The optimal Reference size is {int(_roi_size_optimal)} for average read size {mu}"
    #     )
    # else:
    #     _roi_size_optimal = 2*ref_size+roi_length
    # print("Used reference size is",_roi_size_optimal)
  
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

    return size_dist_ratio_from_array_update(
        size=raw_reads_len,
        k=k,
        q=q,
        roi_count=roi_count,
        roi_length=roi_length,
        m=m,
        ref_size=ref_size,
    )

def size_file_to_array(file: str):
    raw_reads_len = pd.read_csv(file, sep="\t", header=None)
    raw_reads_len = raw_reads_len.iloc[:, 1]
    return raw_reads_len.to_numpy()
