__all__ = [
    "get_normfacts",
    "set_samples_with_only_single_intensity_to_nan",
    "apply_sampleshifts",
    "get_bestmatch_pair",
    "create_distance_matrix",
    "calc_distance",
    "calc_nanvar",
    "calc_nanmedian",
    "update_distance_matrix",
    "get_fcdistrib",
    "determine_anchor_and_shift_sample",
    "shift_samples",
    "get_total_shift",
    "merge_distribs",
    "normalize_dataframe_between_samples",
    "normalize_ion_profiles",
    "normalize_protein_ion_values",
    "drop_nas_if_possible",
    "calculate_fraction_with_no_NAs",
    "NormalizationManager",
    "NormalizationManagerSamples",
    "NormalizationManagerSamplesOnSelectedProteins",
    "NormalizationManagerProtein",
    "SampleShifterLinearToMedian",
    "SampleShifterLinear",
]

import numpy as np
import pandas as pd
import time
import warnings
import directlfq.tracefilter as tracefilter
import logging
import directlfq.config as config

config.setup_logging()
LOGGER = logging.getLogger(__name__)


def get_normfacts(samples):  ##row is the sample column is the features
    "finds optimal scaling factors for samples measured in the same condition and corrects the samples by these scaling factors. Takes a 2d numpy array as input"
    set_samples_with_only_single_intensity_to_nan(samples)
    num_samples = samples.shape[0]
    mergedsamples = np.copy(
        samples
    )  # the virtual "merged" samples will be stored in this array
    sampleidx2shift = dict(
        zip(range(num_samples), np.zeros(num_samples))
    )  # the scaling factors applied to the samples are stored here
    sampleidx2counts = dict(
        zip(range(num_samples), np.ones(num_samples))
    )  # keeps track of how many distributions are merged
    sampleidx2anchoridx = {}  # keeps track of the shifted samples
    exclusion_set = set()  # already clustered samples are stored here
    distance_matrix = create_distance_matrix(samples)
    variance_matrix = create_distance_matrix(samples, metric="variance")
    tracefilter.exclude_unconnected_samples(distance_matrix)
    tracefilter.exclude_unconnected_samples(variance_matrix)
    # print(f"distance matrix start\n{distance_matrix}")

    for rep in range(num_samples - 1):
        # anchor_idx, shift_idx, min_distance = get_bestmatch_pair(mergedsamples, exclusion_set, sampleidx2counts)
        anchor_idx, shift_idx, min_distance = get_bestmatch_pair(
            distance_matrix, variance_matrix, sampleidx2counts
        )

        # #determine the closest pair of samples (one "shift" sample to be shifted and one "anchor sample which stays the same") and the distance between this pair
        # update the sets

        if anchor_idx == None:
            break
        sampleidx2anchoridx.update({shift_idx: anchor_idx})
        sampleidx2shift.update({shift_idx: min_distance})
        exclusion_set.add(shift_idx)

        anchor_sample = mergedsamples[anchor_idx]
        shift_sample = samples[shift_idx]
        shifted_sample = shift_sample + min_distance

        merged_sample = merge_distribs(
            anchor_sample,
            shifted_sample,
            sampleidx2counts[anchor_idx],
            sampleidx2counts[shift_idx],
        )
        mergedsamples[anchor_idx] = merged_sample

        update_distance_matrix(
            variance_matrix, mergedsamples, anchor_idx, shift_idx, metric="variance"
        )
        update_distance_matrix(distance_matrix, mergedsamples, anchor_idx, shift_idx)

        # print(f"distance matrix after\n{distance_matrix}")
        sampleidx2counts[anchor_idx] += 1

    sampleidx2totalshift = {}
    for i in exclusion_set:
        shift = get_total_shift(sampleidx2anchoridx, sampleidx2shift, i)
        sampleidx2totalshift[i] = shift
        # samples[i] = samples[i]+shift
    return sampleidx2totalshift
    # return samples


def set_samples_with_only_single_intensity_to_nan(samples):
    for idx in range(len(samples)):
        sample = samples[idx]
        if sum(~np.isnan(sample)) < 2:
            sample[:] = np.nan


def apply_sampleshifts(samples, sampleidx2shift):
    for idx in sampleidx2shift.keys():
        samples[idx] = samples[idx] + sampleidx2shift.get(idx)
    return samples


def get_bestmatch_pair(distance_matrix, variance_matrix, sample2counts):
    i, j = np.unravel_index(
        np.argmin(variance_matrix, axis=None), variance_matrix.shape
    )
    min_distance = distance_matrix[i, j]
    # print(f"idxs are {i}, {j} median is {distance_matrix[i][j]} variance is {variance_matrix[i][j]}")
    if min_distance == np.inf:
        return None, None, None
    anchor_idx, shift_idx, min_distance = determine_anchor_and_shift_sample(
        sample2counts, i, j, min_distance
    )  # direction flip of distance if necessary
    return anchor_idx, shift_idx, min_distance


def create_distance_matrix(samples, metric="median"):
    if metric in _COMPILED_METRICS:
        # all pairs in one compiled loop: per pair the same nanmedian / nanvar of the same
        # difference as calc_distance, without a Python call for each of them
        return _create_distance_matrix_compiled(
            np.ascontiguousarray(samples), metric == "variance"
        )
    num_samples = samples.shape[0]
    distance_matrix = np.full((num_samples, num_samples), np.inf)
    for i in range(num_samples):
        for j in range(i + 1, num_samples):  # do every comparison once
            distance_matrix[i, j] = calc_distance(
                metric, samples[i], samples[j]
            )  # the median of the shifted distribution is taken as the distance measure

    return distance_matrix


from numba import njit


def calc_distance(metric, samples_1, samples_2):
    res = None

    if metric == "median":
        res = calc_nanmedian(
            get_fcdistrib(samples_1, samples_2)
        )  # the median of the shifted distribution is taken as the distance measure
    if metric == "variance":
        fcdist = get_fcdistrib(samples_1, samples_2)
        # if sum(~np.isnan(fcdist))<3:
        #   return 1000.0
        res = calc_nanvar(fcdist)
    if metric == "overlap":
        fcdist = get_fcdistrib(samples_1, samples_2)
        res = sum(~np.isnan(fcdist))
    if res == None:
        raise Exception(f"distance metric {metric} not implemented")
    if np.isnan(res):
        return np.inf
    else:
        return res


@njit
def calc_nanvar(fcdist):
    return np.nanvar(fcdist)


@njit
def calc_nanmedian(fcdist):
    return np.nanmedian(fcdist)


# metrics whose pairwise distances are computed in compiled loops
_COMPILED_METRICS = ("median", "variance")


@njit
def _calc_distance_compiled(samples_1, samples_2, use_variance):
    """calc_distance for the metrics "median" and "variance": the same numba kernels on the same difference."""
    fcdist = samples_1 - samples_2
    res = np.nanvar(fcdist) if use_variance else np.nanmedian(fcdist)
    if np.isnan(res):
        return np.inf
    return res


@njit
def _create_distance_matrix_compiled(samples, use_variance):
    num_samples = samples.shape[0]
    distance_matrix = np.full((num_samples, num_samples), np.inf)
    for i in range(num_samples):
        for j in range(i + 1, num_samples):  # do every comparison once
            distance_matrix[i, j] = _calc_distance_compiled(
                samples[i], samples[j], use_variance
            )
    return distance_matrix


@njit
def _update_distance_matrix_compiled(
    distance_matrix, merged_samples, merged_sample_idx, shift_idx, use_variance
):
    for i in range(0, merged_sample_idx):  # update rows of distance matrix
        if distance_matrix[i, merged_sample_idx] == np.inf:
            continue  # do not compare already merged samples
        distance_matrix[i, merged_sample_idx] = _calc_distance_compiled(
            merged_samples[i], merged_samples[merged_sample_idx], use_variance
        )
    for j in range(merged_sample_idx + 1, merged_samples.shape[0]):  # update columns
        if distance_matrix[merged_sample_idx, j] == np.inf:
            continue
        distance_matrix[merged_sample_idx, j] = _calc_distance_compiled(
            merged_samples[merged_sample_idx], merged_samples[j], use_variance
        )
    # shifted samples are excluded by setting distance to infinity
    distance_matrix[shift_idx, :] = np.inf
    distance_matrix[:, shift_idx] = np.inf


def update_distance_matrix(
    distance_matrix, merged_samples, merged_sample_idx, shift_idx, metric="median"
):
    "determine the distances to the newly merged sample"
    if (
        metric in _COMPILED_METRICS
        and distance_matrix.flags.c_contiguous
        and merged_samples.flags.c_contiguous
    ):
        _update_distance_matrix_compiled(
            distance_matrix,
            merged_samples,
            int(merged_sample_idx),
            int(shift_idx),
            metric == "variance",
        )
        return
    for i in range(0, merged_sample_idx):  # update rows of distance matrix
        if (
            distance_matrix[i, merged_sample_idx] == np.inf
        ):  # do not compare already merged samples
            continue
        distance = calc_distance(
            metric, merged_samples[i], merged_samples[merged_sample_idx]
        )
        distance_matrix[i, merged_sample_idx] = distance

    for j in range(
        merged_sample_idx + 1, merged_samples.shape[0]
    ):  # update columns of distance matrix
        if distance_matrix[merged_sample_idx, j] == np.inf:
            continue
        distance = calc_distance(
            metric, merged_samples[merged_sample_idx], merged_samples[j]
        )
        distance_matrix[merged_sample_idx, j] = distance

    distance_matrix[shift_idx] = (
        np.inf
    )  # shifted samples are excluded by setting distance to infinity
    distance_matrix[:, shift_idx] = np.inf


def get_fcdistrib(logvals_rep1, logvals_rep2):
    "generates difference distribution between two samples"
    dist = np.subtract(logvals_rep1, logvals_rep2)
    return dist


def determine_anchor_and_shift_sample(sample2counts, i_min, j_min, min_distance):
    "given two samples, declare the sample with fewer merges as the shift"
    counts_i = sample2counts[i_min]
    counts_j = sample2counts[j_min]
    anchor_idx = i_min if counts_i >= counts_j else j_min
    shift_idx = j_min if anchor_idx == i_min else i_min
    flip = 1 if anchor_idx == i_min else -1
    return anchor_idx, shift_idx, flip * min_distance


def shift_samples(samples, sampleidx2anchoridx, sample2shift):
    for sample_idx in range(samples.shape[0]):
        samples[sample_idx] = samples[sample_idx] + get_total_shift(
            sampleidx2anchoridx, sample2shift, sample_idx
        )


def get_total_shift(sampleidx2anchoridx, sample2shift, sample_idx):
    total_shift = 0.0

    while True:
        total_shift += sample2shift[sample_idx]
        if sample_idx not in sampleidx2anchoridx:  # every shifted sample has an anchor
            break
        sample_idx = sampleidx2anchoridx[sample_idx]

    return total_shift


import time
import numpy as np


def merge_distribs(
    anchor_distrib, shifted_distrib, counts_anchor_distrib, counts_shifted_distrib
):
    "Calculate the average peptide intensities to merge two peptide distributions"

    t_alt = time.time()
    res = np.zeros(len(anchor_distrib))

    nans_anchor = np.isnan(anchor_distrib)
    nans_shifted = np.isnan(shifted_distrib)
    nans_anchor_and_shifted = nans_anchor & nans_shifted
    nans_only_anchor = nans_anchor & ~nans_shifted
    nans_only_shifted = nans_shifted & ~nans_anchor
    no_nans = ~nans_anchor & ~nans_shifted

    idx_anchor_and_shifted = np.where(nans_anchor_and_shifted)
    idx_only_anchor = np.where(nans_only_anchor)
    idx_only_shifted = np.where(nans_only_shifted)
    idx_no_nans = np.where(no_nans)

    res[idx_anchor_and_shifted] = np.nan
    res[idx_only_anchor] = shifted_distrib[idx_only_anchor]
    res[idx_only_shifted] = anchor_distrib[idx_only_shifted]
    res[idx_no_nans] = (
        anchor_distrib[idx_no_nans] * counts_anchor_distrib
        + shifted_distrib[idx_no_nans] * counts_shifted_distrib
    ) / (counts_anchor_distrib + counts_shifted_distrib)
    return res


import pandas as pd


def normalize_dataframe_between_samples(ion_dataframe):
    sample2shift = get_normfacts(drop_nas_if_possible(ion_dataframe).to_numpy())
    df_c_normed = pd.DataFrame(
        apply_sampleshifts(ion_dataframe.to_numpy(), sample2shift),
        index=ion_dataframe.index,
        columns=ion_dataframe.columns,
    )
    return df_c_normed


def normalize_ion_profiles(protein_profile_df):
    protein_profile_numpy = protein_profile_df.to_numpy(
        copy=config.COPY_NUMPY_ARRAYS_DERIVED_FROM_PANDAS
    )
    sample2shift = get_normfacts(protein_profile_numpy)
    df_normed = pd.DataFrame(
        apply_sampleshifts(protein_profile_numpy, sample2shift),
        index=protein_profile_df.index,
        columns=protein_profile_df.columns,
    )
    return df_normed


def normalize_protein_ion_values(peptide_values, num_samples_quadratic):
    """Normalize one protein's ion rows (rows = ions, columns = samples) and return a new array.

    Reproduces the dispatch in ``NormalizationManager._run_normalization`` so the hot
    path can bypass the class and its label-based MultiIndex round-trips:

    - ``n_ions <= num_samples_quadratic``: every row is normalized together with the
      quadratic pairwise-shift procedure, in original (ion-name) order.
    - ``n_ions > num_samples_quadratic``: the ``num_samples_quadratic`` rows with the
      fewest NaNs are normalized quadratically; the remaining rows are each shifted onto
      the column-median of those normalized rows.

    The input array is not mutated.
    """
    arr = peptide_values.astype(float, copy=True)
    k = num_samples_quadratic

    # cf. NormalizationManager._normalize_complete_input_quadratic (normalize_ion_profiles):
    # the quadratic-only path must keep rows in original order -- get_normfacts' pair
    # selection is order-sensitive, so this branch must not be folded into the sorted split.
    if arr.shape[0] <= k:
        sample2shift = get_normfacts(arr)  # mutates single-intensity rows -> NaN
        return apply_sampleshifts(arr, sample2shift)

    # cf. _determine_subset_rows(): positional k-fewest-NaN quadratic split, linear in original order
    nan_counts = np.isnan(arr).sum(axis=1)
    order = np.argsort(nan_counts, kind="stable")
    q_pos = order[:k]
    linear_mask = np.ones(arr.shape[0], dtype=bool)
    linear_mask[q_pos] = False
    lin_pos = np.flatnonzero(linear_mask)

    # cf. _normalize_quadratic_selection()
    q_vals = arr[q_pos].copy()
    sample2shift = get_normfacts(q_vals)  # mutates single-intensity rows -> NaN
    q_normed = apply_sampleshifts(q_vals, sample2shift)
    arr[q_pos] = q_normed

    with warnings.catch_warnings():
        warnings.simplefilter(
            "ignore", category=RuntimeWarning
        )  # all-NaN slices -> NaN
        # cf. _create_reference_sample()
        reference = np.nanmedian(q_normed, axis=0)
        # cf. _shift_remaining_dataframe_to_reference_sample()
        if lin_pos.size:
            shifts = np.nanmedian(reference - arr[lin_pos], axis=1)
            arr[lin_pos] = arr[lin_pos] + shifts[:, None]

    return arr


def drop_nas_if_possible(df):
    df_nonans = df.dropna(axis=1)
    fraction_nonans = calculate_fraction_with_no_NAs(df, df_nonans)
    num_nonans = len(df_nonans.columns)
    if num_nonans < 1000 or fraction_nonans < 0.001:
        LOGGER.info(
            "to few values for normalization without missing values. Including missing values"
        )
        return df
    else:
        return df_nonans


def calculate_fraction_with_no_NAs(df, df_nonnans):
    return len(df_nonnans.columns) / len(df.columns)


import logging


class NormalizationManager:
    def __init__(self, complete_dataframe, num_samples_quadratic=100):
        self.complete_dataframe = complete_dataframe
        self._num_samples_quadratic = num_samples_quadratic
        self._rows_sorted_by_number_valid_values = None
        self._quadratic_subset_rows = None
        self._linear_subset_rows = None
        self._merged_reference_sample = None  # pd.Series with mean intensity
        self.normalization_function = None

    def _run_normalization(self):
        self._check_that_there_are_no_duplicate_rows()
        if len(self.complete_dataframe.index) <= self._num_samples_quadratic:
            self._normalize_complete_input_quadratic()
        else:
            self._normalize_quadratic_and_linear()

    def _check_that_there_are_no_duplicate_rows(self):
        if self.complete_dataframe.index.duplicated().any():
            raise ValueError(
                "There are duplicate rows in the input dataframe. Ensure that there are no duplicate quant_id/ion values."
            )

    def _normalize_complete_input_quadratic(self):
        self.complete_dataframe = self.normalization_function(self.complete_dataframe)

    def _normalize_quadratic_and_linear(self):
        self._determine_subset_rows()
        self._normalize_quadratic_selection()
        self._create_reference_sample()
        self._shift_remaining_dataframe_to_reference_sample()

    def _determine_subset_rows(self):
        self._determine_sorted_rows()
        self._quadratic_subset_rows = self._rows_sorted_by_number_valid_values[
            : self._num_samples_quadratic
        ]
        self._linear_subset_rows = [
            x
            for x in self.complete_dataframe.index
            if x not in self._quadratic_subset_rows
        ]

    def _determine_sorted_rows(self):
        rows = self.complete_dataframe.index
        nan_counts = np.isnan(self.complete_dataframe.to_numpy()).sum(axis=1)
        order = np.argsort(nan_counts, kind="stable")
        self._rows_sorted_by_number_valid_values = [rows[i] for i in order]

    def _normalize_quadratic_selection(self):
        quadratic_subset_dataframe = self.complete_dataframe.loc[
            self._quadratic_subset_rows
        ]
        self.complete_dataframe.loc[self._quadratic_subset_rows, :] = (
            self.normalization_function(quadratic_subset_dataframe)
        )

    def _create_reference_sample(self):
        quadratic_subset_dataframe = self.complete_dataframe.loc[
            self._quadratic_subset_rows
        ]
        self._merged_reference_sample = quadratic_subset_dataframe.median(axis=0)

    def _shift_remaining_dataframe_to_reference_sample(self):
        linear_subset_dataframe = self.complete_dataframe.loc[self._linear_subset_rows]
        linear_shifted_dataframe = SampleShifterLinear(
            linear_subset_dataframe, self._merged_reference_sample
        ).ion_dataframe
        self.complete_dataframe.loc[self._linear_subset_rows, :] = (
            linear_shifted_dataframe
        )

    @staticmethod
    @njit
    def _get_num_nas_in_row(row):
        sum = 0
        isnans = np.isnan(row)
        for is_nan in isnans:
            sum += is_nan
        return sum


class NormalizationManagerSamples(NormalizationManager):
    def __init__(self, complete_dataframe, num_samples_quadratic):
        complete_dataframe = complete_dataframe.T  # the samples to shift are in each row, therefore the df needs to be transposed
        super().__init__(complete_dataframe, num_samples_quadratic)
        self.normalization_function = normalize_dataframe_between_samples
        self._run_normalization()
        self.complete_dataframe = complete_dataframe.T


class NormalizationManagerSamplesOnSelectedProteins(NormalizationManager):
    def __init__(
        self, complete_dataframe, num_samples_quadratic, selected_proteins_file=None
    ):
        complete_dataframe = complete_dataframe.T  # the samples to shift are in each row, therefore the df needs to be transposed
        super().__init__(complete_dataframe, num_samples_quadratic)
        self.normalization_function = self._normalization_function
        self._selected_proteins_file = selected_proteins_file
        self._selected_protein_groups = None
        self._adapt_selected_proteins_to_protein_groups()
        self._run_normalization()
        self.complete_dataframe = complete_dataframe.T

    def _adapt_selected_proteins_to_protein_groups(self):
        if self._selected_proteins_file is not None:
            logging.info("Normalizing only selected proteins")
            selected_proteins = pd.read_csv(
                self._selected_proteins_file, header=None, sep="\t"
            )[0].to_list()
            protein2proteingroup_mapping = self._get_protein2proteingroup_mapping()
            existing_selected_proteins = [
                protein
                for protein in selected_proteins
                if protein in protein2proteingroup_mapping.keys()
            ]
            self._selected_protein_groups = [
                protein2proteingroup_mapping[protein]
                for protein in existing_selected_proteins
            ]

    def _get_protein2proteingroup_mapping(self):
        protein_groups = self.complete_dataframe.columns.get_level_values(0).to_list()
        protein2proteingroup_mapping = {
            protein: protein_group
            for protein_group in protein_groups
            for protein in protein_group.split(";")
        }
        return protein2proteingroup_mapping

    def _normalization_function(self, ion_dataframe):
        if self._selected_protein_groups is not None:
            ion_dataframe_selected = ion_dataframe.loc[:, self._selected_protein_groups]
            sample2shift = get_normfacts(ion_dataframe_selected.to_numpy())
        else:
            ion_dataframe_selected = ion_dataframe
            sample2shift = get_normfacts(
                drop_nas_if_possible(ion_dataframe_selected).to_numpy()
            )

        df_c_normed = pd.DataFrame(
            apply_sampleshifts(
                ion_dataframe.to_numpy(
                    copy=config.COPY_NUMPY_ARRAYS_DERIVED_FROM_PANDAS
                ),
                sample2shift,
            ),
            index=ion_dataframe.index,
            columns=ion_dataframe.columns,
        )
        return df_c_normed

    def _create_reference_sample(self):
        if self._selected_protein_groups is not None:
            quadratic_subset_dataframe = self.complete_dataframe.loc[
                self._quadratic_subset_rows, self._selected_protein_groups
            ]
        else:
            quadratic_subset_dataframe = self.complete_dataframe.loc[
                self._quadratic_subset_rows, :
            ]
        self._merged_reference_sample = quadratic_subset_dataframe.median(axis=0)

    def _shift_remaining_dataframe_to_reference_sample(self):
        linear_subset_dataframe = self.complete_dataframe.loc[self._linear_subset_rows]
        linear_shifted_dataframe = SampleShifterLinear(
            linear_subset_dataframe,
            self._merged_reference_sample,
            protein_subset=self._selected_protein_groups,
        ).ion_dataframe
        self.complete_dataframe.loc[self._linear_subset_rows, :] = (
            linear_shifted_dataframe
        )


class NormalizationManagerProtein(NormalizationManager):
    def __init__(self, complete_dataframe, num_samples_quadratic):
        super().__init__(complete_dataframe, num_samples_quadratic)
        self.normalization_function = normalize_ion_profiles
        self._rows_sorted_by_number_valid_values = None
        self._run_normalization()

    def _normalize_quadratic_and_linear(self) -> None:
        """Delegate the two-tier ion normalization to the shared numpy implementation.

        The base class only dispatches here on the ``n_ions > num_samples_quadratic``
        branch, which ``normalize_protein_ion_values`` reproduces exactly; the same
        function backs the numpy hot path in ``protein_intensity_estimation``.
        """
        df = self.complete_dataframe
        arr = normalize_protein_ion_values(
            df.to_numpy(dtype=float), self._num_samples_quadratic
        )
        self.complete_dataframe = pd.DataFrame(arr, index=df.index, columns=df.columns)


class SampleShifterLinearToMedian:
    def __init__(self, ion_dataframe):
        self.ion_dataframe = ion_dataframe
        self._merged_reference_sample = ion_dataframe.median(axis=0)
        self._shift_to_median()

    def _shift_to_median(self):
        self.ion_dataframe = SampleShifterLinear(
            self.ion_dataframe, self._merged_reference_sample
        ).ion_dataframe


class SampleShifterLinear:
    def __init__(self, ion_dataframe, reference_intensities, protein_subset=None):
        self.ion_dataframe = ion_dataframe
        self._protein_subset = protein_subset
        self._ion_dataframe_values = None
        self._reference_intensities = reference_intensities.to_numpy()
        self._define_ion_dataframe_values()
        self._shift_columns_to_reference_sample()
        # self._update_ion_dataframe()

    def _define_ion_dataframe_values(self):
        if self._protein_subset is not None:
            self._ion_dataframe_values = self.ion_dataframe.loc[
                :, self._protein_subset
            ].to_numpy()
        else:
            self._ion_dataframe_values = self.ion_dataframe.to_numpy()

    def _shift_columns_to_reference_sample(self):
        with warnings.catch_warnings():
            warnings.simplefilter(
                "ignore", category=RuntimeWarning
            )  # all-NaN rows -> NaN
            distances = np.nanmedian(
                self._reference_intensities - self._ion_dataframe_values, axis=1
            )
        shifted = self.ion_dataframe.to_numpy() + distances[:, None]
        self.ion_dataframe.iloc[:, :] = shifted

    def _update_ion_dataframe(self):
        self.ion_dataframe.loc[:, :] = self._ion_dataframe_values
