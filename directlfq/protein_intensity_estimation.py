__all__ = [
    "estimate_protein_intensities",
    "get_list_of_tuple_w_protein_profiles_and_shifted_peptides",
    "get_list_with_sequential_processing",
    "get_list_with_multiprocessing",
    "get_configured_multiprocessing_pool",
    "get_input_specification_tuplelist_idx__df__num_samples_quadratic__min_nonan",
    "get_normed_dfs",
    "get_ion_intensity_dataframe_from_list_of_shifted_peptides",
    "add_protein_names_to_ion_ints",
    "add_protein_name_to_ion_df",
    "get_protein_dataframe_from_list_of_protein_profiles",
    "calculate_peptide_and_protein_intensities",
    "get_protein_profile_from_shifted_peptides",
    "get_list_with_protein_value_for_each_sample",
    "ProtvalCutter",
    "OrphanIonRemover",
    "OrphanIonsForDeletionSelector",
    "IonCheckedForOrphan",
]

import pandas as pd
import numpy as np
import directlfq.normalization as lfqnorm
import multiprocess
import itertools
import logging
import directlfq.config as config

config.setup_logging()

LOGGER = logging.getLogger(__name__)


def estimate_protein_intensities(
    normed_df, min_nonan, num_samples_quadratic, num_cores
):
    """ "Performs the LFQ protein intensity estimation. The input is a normalized ion intensity dataframe. The output is the lfq protein intensity dataframe and the lfq ion intensity dataframe.

    Args:
        normed_df (pd.DataFrame): A pandas dataframe that contains the multi-index of [config.PROTEIN_ID, config.QUANT_ID]. The columns are the sample names and the values are the ion intensities. Zero value are replaced with NaNs and the dataframe is subsequently log-transformed. The dataframe needs to be sorted by the protein IDs, as the subsequent functions assume this.
        min_nonan (int): minimum number of NaNs
        num_samples_quadratic (int): minimum number of samples to use for the quadratic normalization
        num_cores (int): number of cores to use for the multiprocessing. If set to 1, the processing is done sequentially.

    Returns:
        tuple[protein_intensity_df, ion_intensity_df]: protein intensity dataframe and an ion intensity dataframe. The ion intensity dataframe is only compiled if the config.COMPILE_NORMALIZED_ION_TABLE is set to True.
    """

    allprots = list(normed_df.index.get_level_values(0).unique())
    LOGGER.info(f"{len(allprots)} lfq-groups total")

    # A group with one ion needs no ion alignment, so its result follows directly from
    # its row. Estimating such groups one by one costs a DataFrame and a pickling round
    # trip each, which dominates the run time when most groups have one ion.
    is_single_ion = _get_single_ion_row_mask(normed_df)
    if num_samples_quadratic < 1:
        # the linear normalization path is not reproduced by the short-cut
        is_single_ion[:] = False
    single_ion_df = normed_df[is_single_ion]
    multi_ion_df = normed_df[~is_single_ion]
    LOGGER.info(
        f"{single_ion_df.index.get_level_values(0).nunique()} lfq-groups with a single ion"
    )

    protein_dfs = []
    ion_dfs = []
    if len(multi_ion_df.index) > 0:
        list_of_tuple_w_protein_profiles_and_shifted_peptides = (
            get_list_of_tuple_w_protein_profiles_and_shifted_peptides(
                multi_ion_df, num_samples_quadratic, min_nonan, num_cores
            )
        )
        protein_dfs.append(
            get_protein_dataframe_from_list_of_protein_profiles(
                list_of_tuple_w_protein_profiles_and_shifted_peptides=list_of_tuple_w_protein_profiles_and_shifted_peptides,
                normed_df=normed_df,
            )
        )
        if config.COMPILE_NORMALIZED_ION_TABLE:
            ion_dfs.append(
                get_ion_intensity_dataframe_from_list_of_shifted_peptides(
                    list_of_tuple_w_protein_profiles_and_shifted_peptides,
                    column_names=normed_df.columns,
                )
            )
    if len(single_ion_df.index) > 0:
        single_protein_df, single_ion_ion_df = _estimate_single_ion_groups(
            single_ion_df, min_nonan
        )
        protein_dfs.append(single_protein_df)
        ion_dfs.append(single_ion_ion_df)

    protein_order = pd.Index(allprots)
    protein_df = _concat_in_protein_order(
        protein_dfs, protein_df_column_or_level=config.PROTEIN_ID, order=protein_order
    ).reset_index(drop=True)
    if config.COMPILE_NORMALIZED_ION_TABLE:
        ion_df = _concat_in_protein_order(
            ion_dfs, protein_df_column_or_level="protein", order=protein_order
        )
    else:
        ion_df = None

    return protein_df, ion_df


def _get_single_ion_row_mask(normed_df):
    """True for the rows of groups with exactly one ion. normed_df is sorted by group."""
    protein_names = normed_df.index.get_level_values(0).to_numpy()
    group_starts = find_nameswitch_indices(protein_names)
    group_sizes = np.diff(group_starts)
    return np.repeat(group_sizes == 1, group_sizes)


def _estimate_single_ion_groups(single_ion_df, min_nonan):
    """The estimation of calculate_peptide_and_protein_intensities for groups with one ion.

    For one ion, the protein normalization only removes rows with fewer than two values
    (get_normfacts, if there are at least two samples), and the protein profile is the
    ion profile: the median over one value is the value, and the scaling factor is 1.
    A group whose row has no value, or any group if min_nonan > 1, has no profile.
    """
    values = single_ion_df.to_numpy(copy=True)
    if values.shape[1] >= 2:
        lfqnorm.set_samples_with_only_single_intensity_to_nan(values)

    protein_names = single_ion_df.index.get_level_values(0).to_numpy()
    ion_names = single_ion_df.index.get_level_values(1).to_numpy()

    has_profile = ~np.isnan(values).all(axis=1)
    if min_nonan > 1:
        has_profile[:] = False
    protein_df = 2 ** pd.DataFrame(
        values[has_profile],
        index=pd.Index(protein_names[has_profile], name=config.PROTEIN_ID),
        columns=single_ion_df.columns,
    )
    protein_df = protein_df.replace(np.nan, 0).reset_index()

    ion_df = None
    if config.COMPILE_NORMALIZED_ION_TABLE:
        ion_df = pd.DataFrame(np.nan_to_num(2**values))
        ion_df.columns = single_ion_df.columns
        ion_df["ion"] = ion_names
        ion_df["protein"] = protein_names
        ion_df = ion_df.set_index(["protein", "ion"])
    return protein_df, ion_df


def _concat_in_protein_order(dfs, protein_df_column_or_level, order):
    """Concatenates the per-part tables and restores the group order of the input."""
    merged = pd.concat(dfs)
    if protein_df_column_or_level in merged.columns:
        protein_names = merged[protein_df_column_or_level]
    else:
        protein_names = merged.index.get_level_values(protein_df_column_or_level)
    position = order.get_indexer(protein_names)
    return merged.iloc[np.argsort(position, kind="stable")]


def get_list_of_tuple_w_protein_profiles_and_shifted_peptides(
    normed_df, num_samples_quadratic, min_nonan, num_cores
):
    input_specification_tuplelist_idx__df__num_samples_quadratic__min_nonan = (
        get_input_specification_tuplelist_idx__df__num_samples_quadratic__min_nonan(
            normed_df, num_samples_quadratic, min_nonan
        )
    )

    if num_cores is not None and num_cores <= 1:
        list_of_tuple_w_protein_profiles_and_shifted_peptides = (
            get_list_with_sequential_processing(
                input_specification_tuplelist_idx__df__num_samples_quadratic__min_nonan
            )
        )
    else:
        list_of_tuple_w_protein_profiles_and_shifted_peptides = (
            get_list_with_multiprocessing(
                input_specification_tuplelist_idx__df__num_samples_quadratic__min_nonan,
                num_cores,
            )
        )
    return list_of_tuple_w_protein_profiles_and_shifted_peptides


def get_input_specification_tuplelist_idx__df__num_samples_quadratic__min_nonan(
    normed_df, num_samples_quadratic, min_nonan
):
    list_of_normed_dfs = get_normed_dfs(normed_df)
    return zip(
        range(len(list_of_normed_dfs)),
        list_of_normed_dfs,
        itertools.repeat(num_samples_quadratic),
        itertools.repeat(min_nonan),
    )


def get_normed_dfs(normed_df):
    protein_names = normed_df.index.get_level_values(0).to_numpy()
    ion_names = normed_df.index.get_level_values(1).to_numpy()
    normed_array = normed_df.to_numpy()
    indices_of_proteinname_switch = find_nameswitch_indices(protein_names)
    results_list = [
        get_subdf(
            normed_array, indices_of_proteinname_switch, idx, protein_names, ion_names
        )
        for idx in range(len(indices_of_proteinname_switch) - 1)
    ]

    return results_list


def find_nameswitch_indices(arr):
    change_indices = np.where(arr[:-1] != arr[1:])[0] + 1

    # Add the index 0 for the start of the first element
    start_indices = np.insert(change_indices, 0, 0)

    # Append the index of the last element
    start_indices = np.append(start_indices, len(arr))

    return start_indices


def get_subdf(
    normed_array, indices_of_proteinname_switch, idx, protein_names, ion_names
):
    start_switch = indices_of_proteinname_switch[idx]
    end_switch = indices_of_proteinname_switch[idx + 1]
    sub_array = normed_array[start_switch:end_switch]
    index_sub_array = pd.MultiIndex.from_arrays(
        [protein_names[start_switch:end_switch], ion_names[start_switch:end_switch]],
        names=[config.PROTEIN_ID, config.QUANT_ID],
    )
    return pd.DataFrame(sub_array, index=index_sub_array)


def get_list_with_sequential_processing(
    input_specification_tuplelist_idx__df__num_samples_quadratic__min_nonan,
):
    list_of_tuple_w_protein_profiles_and_shifted_peptides = list(
        map(
            lambda x: calculate_peptide_and_protein_intensities(*x),
            input_specification_tuplelist_idx__df__num_samples_quadratic__min_nonan,
        )
    )
    return list_of_tuple_w_protein_profiles_and_shifted_peptides


def get_list_with_multiprocessing(
    input_specification_tuplelist_idx__df__num_samples_quadratic__min_nonan, num_cores
):
    pool = get_configured_multiprocessing_pool(num_cores)
    list_of_tuple_w_protein_profiles_and_shifted_peptides = pool.starmap(
        calculate_peptide_and_protein_intensities,
        input_specification_tuplelist_idx__df__num_samples_quadratic__min_nonan,
    )
    pool.close()
    return list_of_tuple_w_protein_profiles_and_shifted_peptides


def get_configured_multiprocessing_pool(num_cores):
    multiprocess.freeze_support()
    if num_cores is None:
        num_cores = (
            multiprocess.cpu_count() if multiprocess.cpu_count() < 60 else 60
        )  # windows upper thread limit
    pool = multiprocess.Pool(num_cores)
    LOGGER.info(f"using {pool._processes} processes")
    return pool


def calculate_peptide_and_protein_intensities(
    idx, peptide_intensity_df, num_samples_quadratic, min_nonan
):
    if len(peptide_intensity_df.index) > 1:
        peptide_intensity_df = ProtvalCutter(
            peptide_intensity_df, maximum_df_length=100
        ).get_dataframe()

    if config.LOG_PROCESSED_PROTEINS and (
        idx % config.LOG_PROCESSED_PROTEINS_INTERVAL == 0
    ):
        LOGGER.info(f"lfq-object {idx}")
    summed_pepint = np.nansum(2**peptide_intensity_df)

    if peptide_intensity_df.shape[1] < 2:
        shifted_peptides = peptide_intensity_df
    else:
        shifted_peptides = lfqnorm.NormalizationManagerProtein(
            peptide_intensity_df, num_samples_quadratic=num_samples_quadratic
        ).complete_dataframe

    protein_profile = get_protein_profile_from_shifted_peptides(
        shifted_peptides, summed_pepint, min_nonan
    )

    return protein_profile, shifted_peptides


def get_protein_profile_from_shifted_peptides(
    normalized_peptide_profile_df, summed_pepints, min_nonan
):
    intens_vec = get_list_with_protein_value_for_each_sample(
        normalized_peptide_profile_df, min_nonan
    )
    intens_vec = np.array(intens_vec)
    summed_intensity = np.nansum(2**intens_vec)
    if summed_intensity == 0:  # this means all elements in intens vec are nans
        return None
    intens_conversion_factor = summed_pepints / summed_intensity
    scaled_vec = intens_vec + np.log2(intens_conversion_factor)
    return scaled_vec


def get_list_with_protein_value_for_each_sample(
    normalized_peptide_profile_df, min_nonan
):
    intens_vec = []
    for sample in normalized_peptide_profile_df.columns:
        reps = normalized_peptide_profile_df.loc[:, sample].to_numpy()
        nonan_elems = sum(~np.isnan(reps))
        if nonan_elems >= min_nonan:
            intens_vec.append(np.nanmedian(reps))
        else:
            intens_vec.append(np.nan)
    return intens_vec


import pandas as pd
from numba import njit


class ProtvalCutter:
    def __init__(self, protvals_df, maximum_df_length=100):
        self._protvals_df = protvals_df
        self._maximum_df_length = maximum_df_length
        self._dataframe_too_long = None
        self._sorted_idx = None
        self._check_if_df_too_long_and_sort_index_if_so()

    def _check_if_df_too_long_and_sort_index_if_so(self):
        self._dataframe_too_long = (
            len(self._protvals_df.index) > self._maximum_df_length
        )
        if self._dataframe_too_long:
            self._determine_nansorted_df_index()

    def _determine_nansorted_df_index(self):
        """Sorts the dataframe index primarily by number of NaN values (ascending) and secondarily by summed intensity (descending). Sorting by intensties in case multiple ions have identical missing value counts. We expect initial sorting by ion name (which is done in the run_lfq module) to be deterministic.

        The sorting prioritizes:
        1. Rows with fewer NaN values come first
        2. For rows with equal number of NaNs, higher intensity sums come first
        """
        idxs = self._protvals_df.index
        self._sorted_idx = sorted(
            idxs,
            key=lambda idx: (
                sum(
                    np.isnan(self._protvals_df.loc[idx].to_numpy())
                ),  # First by number of NaNs (ascending)
                -np.nansum(
                    self._protvals_df.loc[idx].to_numpy()
                ),  # Then by sum of intensities (descending)
            ),
        )

    @staticmethod
    @njit
    def _get_num_nas_in_row(row):
        sum = 0
        isnans = np.isnan(row)
        for is_nan in isnans:
            sum += is_nan
        return sum

    def get_dataframe(self):
        if self._dataframe_too_long:
            return self._get_shortened_dataframe()
        else:
            return self._protvals_df

    def _get_shortened_dataframe(self):
        shortened_index = self._sorted_idx[: self._maximum_df_length]
        return self._protvals_df.loc[shortened_index]


def get_ion_intensity_dataframe_from_list_of_shifted_peptides(
    list_of_tuple_w_protein_profiles_and_shifted_peptides, column_names
):
    ion_names = []
    ion_vals = []
    protein_names = []
    for idx in range(len(list_of_tuple_w_protein_profiles_and_shifted_peptides)):
        ion_df = list_of_tuple_w_protein_profiles_and_shifted_peptides[idx][1]
        protein_name = ion_df.index.get_level_values(0)[0]
        ion_names += ion_df.index.get_level_values(1).tolist()
        ion_vals.append(ion_df.to_numpy())
        protein_names.extend([protein_name] * len(ion_df.index))
    merged_ions = 2 ** np.concatenate(ion_vals)
    merged_ions = np.nan_to_num(merged_ions)
    ion_df = pd.DataFrame(merged_ions)
    ion_df.columns = column_names
    ion_df["ion"] = ion_names
    ion_df["protein"] = protein_names
    ion_df = ion_df.set_index(["protein", "ion"])
    return ion_df


def add_protein_names_to_ion_ints(ion_ints, allprots):
    ion_ints = [
        add_protein_name_to_ion_df(ion_ints[idx], allprots[idx])
        for idx in range(len(ion_ints))
    ]
    return ion_ints


def add_protein_name_to_ion_df(ion_df, protein):
    ion_df[config.PROTEIN_ID] = protein
    ion_df = ion_df.reset_index().set_index([config.PROTEIN_ID, config.QUANT_ID])
    return ion_df


def get_protein_dataframe_from_list_of_protein_profiles(
    list_of_tuple_w_protein_profiles_and_shifted_peptides, normed_df
):
    index_list = []
    profile_list = []

    list_of_protein_profiles = [
        x[0] for x in list_of_tuple_w_protein_profiles_and_shifted_peptides
    ]
    allprots = [
        x[1].index.get_level_values(0)[0]
        for x in list_of_tuple_w_protein_profiles_and_shifted_peptides
    ]

    for idx in range(len(allprots)):
        if list_of_protein_profiles[idx] is None:
            continue
        index_list.append(allprots[idx])
        profile_list.append(list_of_protein_profiles[idx])

    index_for_protein_df = pd.Index(data=index_list, name=config.PROTEIN_ID)
    protein_df = 2 ** pd.DataFrame(
        profile_list, index=index_for_protein_df, columns=normed_df.columns
    )
    protein_df = protein_df.replace(np.nan, 0)
    protein_df = protein_df.reset_index()
    return protein_df
