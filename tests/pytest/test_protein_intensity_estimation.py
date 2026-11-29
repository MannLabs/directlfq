"""Tests for directlfq.protein_intensity_estimation, salvaged from nbdev_nbs/03_protein_intensity_estimation.ipynb."""

import numpy as np
import pandas as pd
import pytest

import directlfq.protein_intensity_estimation as lfq_protint
import directlfq.test_utils as lfq_testutils


def test_sorting_by_num_nans():
    vals1 = np.array([9, np.nan, np.nan, np.nan])
    vals2 = np.array([5, 6, np.nan, np.nan])
    vals3 = np.array([1, 2, 3, np.nan])

    df = pd.DataFrame([vals1, vals2, vals3], index=[["P", "P", "P"], ["A", "B", "C"]])
    pcutter = lfq_protint.ProtvalCutter(df, maximum_df_length=2)
    sorted_idx = pcutter._sorted_idx
    df_sorted = df.loc[sorted_idx]

    assert np.allclose(df_sorted.iloc[2].to_numpy(), vals1, equal_nan=True)
    assert np.allclose(df_sorted.iloc[0].to_numpy(), vals3, equal_nan=True)


def test_cutting_of_df():
    vals1 = np.array([9, np.nan, np.nan, np.nan])
    vals2 = np.array([5, 6, np.nan, np.nan])
    vals3 = np.array([1, 2, 3, np.nan])

    df = pd.DataFrame([vals1, vals2, vals3], index=[["A", "B", "C"]])
    pcutter = lfq_protint.ProtvalCutter(df, maximum_df_length=2)
    cut_df = pcutter.get_dataframe()
    ion_idx = [x[0] for x in cut_df.index]
    assert ion_idx == ["C", "B"]


def test_that_protein_intensities_are_retained():
    peptide1 = lfq_testutils.PeptideProfile(
        protein_name="protA",
        fraction_zeros_in_profile=0.1,
        systematic_peptide_shift=3000,
        add_noise=True,
    )
    peptide2 = lfq_testutils.PeptideProfile(
        protein_name="protA",
        fraction_zeros_in_profile=0,
        systematic_peptide_shift=3,
        add_noise=True,
    )
    peptide3 = lfq_testutils.PeptideProfile(
        protein_name="protA",
        fraction_zeros_in_profile=0,
        systematic_peptide_shift=0.1,
        add_noise=True,
    )
    peptide4 = lfq_testutils.PeptideProfile(
        protein_name="protA",
        fraction_zeros_in_profile=0,
        systematic_peptide_shift=100,
        add_noise=True,
    )
    peptide_profiles = [peptide1, peptide2, peptide3, peptide4]
    summed_intensity_protein = sum(
        [np.nansum(x.peptide_profile_vector) for x in peptide_profiles]
    )

    protein_df = lfq_testutils.ProteinProfileGenerator(
        peptide_profiles
    ).protein_profile_dataframe
    protein_df_normed, _ = lfq_protint.estimate_protein_intensities(
        protein_df, min_nonan=1, num_samples_quadratic=100, num_cores=1
    )
    summed_lfq_intensities = np.sum(protein_df_normed.iloc[0, 1:].to_numpy())
    assert np.allclose(summed_lfq_intensities, summed_intensity_protein)


def test_that_multiple_proteins_are_handled():
    peptide1 = lfq_testutils.PeptideProfile(
        protein_name="protA",
        fraction_zeros_in_profile=0.1,
        systematic_peptide_shift=3000,
        add_noise=True,
    )
    peptide2 = lfq_testutils.PeptideProfile(
        protein_name="protA",
        fraction_zeros_in_profile=0,
        systematic_peptide_shift=3,
        add_noise=True,
    )
    peptide3 = lfq_testutils.PeptideProfile(
        protein_name="protA",
        fraction_zeros_in_profile=0,
        systematic_peptide_shift=0.1,
        add_noise=True,
    )
    peptide4 = lfq_testutils.PeptideProfile(
        protein_name="protB",
        fraction_zeros_in_profile=0,
        systematic_peptide_shift=100,
        add_noise=True,
    )
    peptide5 = lfq_testutils.PeptideProfile(
        protein_name="protC",
        fraction_zeros_in_profile=0,
        systematic_peptide_shift=100,
        add_noise=True,
    )
    peptide6 = lfq_testutils.PeptideProfile(
        protein_name="protD",
        fraction_zeros_in_profile=0,
        systematic_peptide_shift=100,
        add_noise=True,
    )
    peptide7 = lfq_testutils.PeptideProfile(
        protein_name="protD",
        fraction_zeros_in_profile=0,
        systematic_peptide_shift=100,
        add_noise=True,
    )
    peptide8 = lfq_testutils.PeptideProfile(
        protein_name="protD",
        fraction_zeros_in_profile=0,
        systematic_peptide_shift=100,
        add_noise=True,
    )

    peptide_profiles = [
        peptide1,
        peptide2,
        peptide3,
        peptide4,
        peptide5,
        peptide6,
        peptide7,
        peptide8,
    ]
    protein_df = lfq_testutils.ProteinProfileGenerator(
        peptide_profiles
    ).protein_profile_dataframe
    protein_df_normed, _ = lfq_protint.estimate_protein_intensities(
        protein_df, min_nonan=1, num_samples_quadratic=100, num_cores=1
    )
    assert len(protein_df_normed.index) == 4


def test_nameswitch_indices_are_recovered_correctly():
    array = np.array(["a", "a", "a", "b", "c", "c", "d"])
    start_indices = lfq_protint.find_nameswitch_indices(array)

    assert (array[start_indices[0] : start_indices[1]] == "a").all()
    assert len(array[start_indices[0] : start_indices[1]]) == 3

    assert (array[start_indices[1] : start_indices[2]] == "b").all()
    assert len(array[start_indices[1] : start_indices[2]]) == 1

    assert (array[start_indices[2] : start_indices[3]] == "c").all()
    assert len(array[start_indices[2] : start_indices[3]]) == 2

    assert (array[start_indices[3] : start_indices[4]] == "d").all()
    assert len(array[start_indices[3] : start_indices[4]]) == 1


SINGLE_ION_TEST_SEED = 0


def _make_normed_df(num_samples, rng):
    """Log2 ion intensities for proteins with one ion and proteins with several ions.

    The table includes single-ion rows with only one value and with no value, because
    the normalization and min_nonan treat those rows differently.
    """
    ion_counts = {
        "protA": 3,
        "protB": 1,
        "protC": 1,
        "protD": 2,
        "protE": 1,
        "protF": 1,
        "protG": 4,
        "protH": 1,
    }
    protein_names = [p for p, n in ion_counts.items() for _ in range(n)]
    ion_names = [f"{p}_ion{i}" for p, n in ion_counts.items() for i in range(n)]
    values = rng.normal(20, 2, size=(len(protein_names), num_samples))
    values[rng.random(values.shape) < 0.2] = np.nan
    single_value_row = ion_names.index("protC_ion0")
    values[single_value_row, 1:] = np.nan
    empty_row = ion_names.index("protE_ion0")
    values[empty_row, :] = np.nan
    index = pd.MultiIndex.from_arrays(
        [protein_names, ion_names], names=["protein", "ion"]
    )
    return pd.DataFrame(
        values, index=index, columns=[f"s{i}" for i in range(num_samples)]
    )


def _estimate_per_group(normed_df, min_nonan, num_samples_quadratic):
    """The per-group estimation for every protein, as before single-ion groups were short-cut."""
    profiles_and_ions = (
        lfq_protint.get_list_of_tuple_w_protein_profiles_and_shifted_peptides(
            normed_df, num_samples_quadratic, min_nonan, num_cores=1
        )
    )
    protein_df = lfq_protint.get_protein_dataframe_from_list_of_protein_profiles(
        profiles_and_ions, normed_df=normed_df
    )
    ion_df = lfq_protint.get_ion_intensity_dataframe_from_list_of_shifted_peptides(
        profiles_and_ions, column_names=normed_df.columns
    )
    return protein_df, ion_df


def test_single_ion_groups_skip_the_per_group_estimation(monkeypatch):
    # given a table with single-ion and multi-ion proteins
    rng = np.random.default_rng(SINGLE_ION_TEST_SEED)
    normed_df = _make_normed_df(num_samples=6, rng=rng)
    group_sizes = []
    per_group_estimation = lfq_protint.calculate_peptide_and_protein_intensities

    def counting_estimation(
        idx, peptide_intensity_df, num_samples_quadratic, min_nonan
    ):
        group_sizes.append(len(peptide_intensity_df.index))
        return per_group_estimation(
            idx, peptide_intensity_df, num_samples_quadratic, min_nonan
        )

    monkeypatch.setattr(
        lfq_protint, "calculate_peptide_and_protein_intensities", counting_estimation
    )

    # when the protein intensities are estimated
    lfq_protint.estimate_protein_intensities(
        normed_df, min_nonan=1, num_samples_quadratic=100, num_cores=1
    )

    # then only the multi-ion proteins go through the per-group estimation
    assert sorted(group_sizes) == [2, 3, 4]


@pytest.mark.parametrize("num_samples", [1, 6])
@pytest.mark.parametrize("min_nonan", [1, 2])
@pytest.mark.parametrize("num_cores", [1, 2])
def test_estimation_matches_the_per_group_estimation(num_samples, min_nonan, num_cores):
    # given a table with single-ion and multi-ion proteins, and its per-group result
    rng = np.random.default_rng(SINGLE_ION_TEST_SEED)
    normed_df = _make_normed_df(num_samples=num_samples, rng=rng)
    expected_protein_df, expected_ion_df = _estimate_per_group(
        normed_df.copy(), min_nonan=min_nonan, num_samples_quadratic=100
    )

    # when the protein intensities are estimated
    protein_df, ion_df = lfq_protint.estimate_protein_intensities(
        normed_df.copy(),
        min_nonan=min_nonan,
        num_samples_quadratic=100,
        num_cores=num_cores,
    )

    # then the protein and ion tables are identical to the per-group result
    pd.testing.assert_frame_equal(protein_df, expected_protein_df)
    pd.testing.assert_frame_equal(ion_df, expected_ion_df)
