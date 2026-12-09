import numpy as np
import pandas as pd
import pytest

import oge.egrid_comparison as egrid_comparison
from oge.column_checks import apply_dtypes

REPORT_DATE = pd.Timestamp("2023-01-01")


@pytest.fixture
def source_and_disposition():
    """Raw EIA-923 sources and dispositions of nonutility plants in 2023.

    - Plant 10, an industrial plant, generates 300 MWh and reports 500 MWh of direct
      use, which includes electricity it bought from the grid, so EIA counts 300 MWh
      (capped at gross generation).
    - Plant 11 generates 300 MWh and reports 100 MWh of direct use, which all counts.
    - Plant 12 reports direct use but no gross generation, so it adds nothing.
    - Plant 13 in Puerto Rico and plant 15 without a state should be left out.
    - Plant 14, a battery, discharges 90 MWh and reports its 100 MWh of charging as
      direct use, so EIA counts 90 MWh.
    """
    return apply_dtypes(
        pd.DataFrame(
            {
                "report_date": [REPORT_DATE] * 6,
                "plant_id_eia": [10, 11, 12, 13, 14, 15],
                "state": ["OH", "OH", "OH", "PR", "CA", np.nan],
                "gross_generation_mwh": [300.0, 300.0, np.nan, 100.0, 90.0, 100.0],
                "incoming_electricity_mwh": [250.0, np.nan, 0.0, 0.0, 100.0, 0.0],
                "direct_use_mwh": [500.0, 100.0, 20.0, 50.0, 100.0, 50.0],
            }
        )
    )


@pytest.fixture
def national_grid_gross_loss():
    """OGE's national grid gross loss results, with only the columns that eGRID's
    method uses: 70 MWh of losses, of which 20 MWh are short-form utilities' estimated
    losses, so 50 MWh were reported, 9,000 MWh of net generation and 200 MWh of
    international imports.
    """
    return pd.DataFrame(
        {
            "report_date": [REPORT_DATE],
            "region": ["united_states"],
            "losses_mwh": [70.0],
            "short_form_losses_mwh": [20.0],
            "net_generation_mwh": [9000.0],
            "international_imports_mwh": [200.0],
        }
    )


def test_calculate_eia_direct_use(source_and_disposition):
    """EIA's direct use should cap each plant's direct use at its gross generation, as
    in EIA's State Electricity Profiles, without subtracting the electricity the plant
    bought, and leave out the territories and plants without a state (300 + 100 + 90).
    """
    result = egrid_comparison.calculate_eia_direct_use(source_and_disposition)

    assert result == pytest.approx(490.0)


def test_calculate_egrid_grid_gross_loss(national_grid_gross_loss):
    """eGRID's national grid gross loss should divide reported losses by total
    disposition without exports (net generation plus imports) minus EIA's direct use.
    """
    result = egrid_comparison.calculate_egrid_grid_gross_loss(
        national_grid_gross_loss, 100.0
    ).iloc[0]

    assert result["losses_mwh"] == 50.0
    assert result["total_disposition_mwh"] == pytest.approx(9200.0)
    assert result["direct_use_mwh"] == 100.0
    assert result["grid_gross_loss"] == pytest.approx(50.0 / 9100.0)


def test_compare_values():
    """Each value should be listed with eGRID's value, the recalculated value, and the
    difference between them, in MWh and as a percentage of eGRID's value.
    """
    egrid_values = pd.DataFrame({"losses_mwh": [200.0], "grid_gross_loss": [0.05]})
    recalculated_values = pd.DataFrame(
        {"losses_mwh": [210.0], "grid_gross_loss": [0.05]}
    )

    result = egrid_comparison.compare_values(
        egrid_values, recalculated_values, ["losses_mwh", "grid_gross_loss"]
    ).set_index("value")

    assert result.loc["losses_mwh", "egrid_value"] == 200.0
    assert result.loc["losses_mwh", "recalculated_value"] == 210.0
    assert result.loc["losses_mwh", "difference"] == pytest.approx(10.0)
    assert result.loc["losses_mwh", "percent_difference"] == pytest.approx(5.0)
    assert result.loc["grid_gross_loss", "difference"] == pytest.approx(0.0)


def test_compare_grid_gross_loss_to_egrid(
    monkeypatch, source_and_disposition, national_grid_gross_loss
):
    """eGRID's national values should be compared with the values recalculated from
    OGE's data, for each value on eGRID's grid gross loss sheet.

    eGRID's sheet and OGE's table also have values for each interconnection, which
    should be left out, since only the national value is compared. The loaders are
    replaced with stubs that return the test data.
    """
    # OGE's table has the interconnections first, with much smaller values
    eastern = national_grid_gross_loss.assign(
        region="eastern",
        losses_mwh=1.0,
        short_form_losses_mwh=0.0,
        net_generation_mwh=10.0,
        international_imports_mwh=0.0,
    )
    grid_gross_loss = pd.concat([eastern, national_grid_gross_loss], ignore_index=True)
    egrid_loss = pd.DataFrame(
        {
            "region": ["Eastern", "U.S."],
            "losses_mwh": [40.0, 55.0],
            "total_disposition_mwh": [7000.0, 9200.0],
            "direct_use_mwh": [80.0, 110.0],
            "grid_gross_loss": [0.006, 0.006],
        }
    )
    monkeypatch.setattr(
        egrid_comparison.load_data,
        "load_egrid_grid_gross_loss",
        lambda year: egrid_loss,
    )
    monkeypatch.setattr(
        egrid_comparison.load_data,
        "load_raw_eia923_source_and_disposition",
        lambda year: source_and_disposition,
    )

    result = egrid_comparison.compare_grid_gross_loss_to_egrid(2023, grid_gross_loss)

    assert list(result["value"]) == egrid_comparison.GRID_GROSS_LOSS_VALUES
    assert (result["report_date"] == REPORT_DATE).all()
    result = result.set_index("value")
    # the U.S. values are compared, not the interconnections'
    assert result.loc["losses_mwh", "egrid_value"] == 55.0
    assert result.loc["losses_mwh", "recalculated_value"] == 50.0
    assert result.loc["direct_use_mwh", "egrid_value"] == 110.0
    assert result.loc["direct_use_mwh", "recalculated_value"] == pytest.approx(490.0)
    assert result.loc["grid_gross_loss", "recalculated_value"] == pytest.approx(
        50.0 / (9200.0 - 490.0)
    )


def test_compare_results_to_egrid(monkeypatch, tmp_path, national_grid_gross_loss):
    """Each comparison should read OGE's results files and be written to the data
    quality metrics, and comparisons whose results don't exist for the year should be
    skipped.

    - Grid gross loss is read from its results file, and its comparison is written as
      `grid_gross_loss_egrid_comparison`.
    - Before grid gross loss is calculated (2015), nothing is read or written.

    The comparison and the writer are replaced with stubs.
    """
    (tmp_path / "2023" / "grid_gross_loss").mkdir(parents=True)
    national_grid_gross_loss.to_csv(
        tmp_path / "2023" / "grid_gross_loss" / "grid_gross_loss.csv", index=False
    )
    compared = []
    written = []
    monkeypatch.setattr(egrid_comparison.os.path, "exists", lambda path: True)
    monkeypatch.setattr(
        egrid_comparison, "results_folder", lambda path: str(tmp_path / path)
    )
    monkeypatch.setattr(
        egrid_comparison,
        "compare_grid_gross_loss_to_egrid",
        lambda year, grid_gross_loss: compared.append(grid_gross_loss) or "comparison",
    )
    monkeypatch.setattr(
        egrid_comparison.output_data,
        "output_data_quality_metrics",
        lambda df, file_name, path_prefix, skip_outputs: written.append(
            (df, file_name, path_prefix)
        ),
    )

    egrid_comparison.compare_results_to_egrid(2023, "2023/")
    # the results file is read, with its dates
    assert compared[0]["report_date"].iloc[0] == REPORT_DATE
    assert compared[0]["losses_mwh"].iloc[0] == 70.0
    assert written == [("comparison", "grid_gross_loss_egrid_comparison", "2023/")]

    # grid gross loss isn't calculated before 2016, so there's nothing to compare
    written.clear()
    egrid_comparison.compare_results_to_egrid(2015, "2015/")
    assert written == []


@pytest.mark.parametrize(
    "egrid_file_exists, skip_outputs", [(False, False), (True, True)]
)
def test_compare_results_to_egrid_skips(monkeypatch, egrid_file_exists, skip_outputs):
    """Nothing should be compared or written when outputs are skipped, since the
    results files aren't written, or when the year has no eGRID data file (for example,
    a year that eGRID hasn't published yet), rather than stopping the pipeline.
    """
    written = []
    monkeypatch.setattr(
        egrid_comparison.os.path, "exists", lambda path: egrid_file_exists
    )
    monkeypatch.setattr(
        egrid_comparison.output_data,
        "output_data_quality_metrics",
        lambda *args: written.append(args),
    )

    egrid_comparison.compare_results_to_egrid(2024, "2024/", skip_outputs)

    assert written == []
