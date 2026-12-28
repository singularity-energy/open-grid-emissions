"""Source row tracking for the emission factor reference tables."""

from collections.abc import Callable

import pandas as pd
import pytest

from oge import create_nox_so2_factors as factors
from oge import load_data
from oge.filepaths import reference_table_folder


@pytest.mark.parametrize(
    "filename, table",
    [
        ("emission_factors_for_co2_ch4_n2o.csv", "C-1"),
        ("geothermal_emission_factors.csv", "C-6"),
        ("emission_factors_for_so2.csv", "A.1"),
        ("emission_factors_for_nox.csv", "A.2"),
    ],
)
def test_reference_tables_have_sources(filename: str, table: str) -> None:
    """Every factor should cite its source table, including zero and proxy rows."""
    df = pd.read_csv(reference_table_folder(filename))
    assert (
        df["data_source"].str.contains(f"Table {table}: ", regex=False, na=False).all()
    )


@pytest.mark.parametrize(
    "generate, table",
    [
        (factors.generate_so2_emission_factor_reference_table, "A.1"),
        (factors.generate_nox_emission_factor_reference_table, "A.2"),
    ],
)
def test_generated_factors_keep_source_fuel(
    monkeypatch: pytest.MonkeyPatch, generate: Callable[[], pd.DataFrame], table: str
) -> None:
    """Boilers and turbines should retain their source fuel after proxy expansion.

    OGE copies two EIA fuels into three additional fuel codes.
    """

    def read_table(*args: object, names: list[str], **kwargs: object) -> pd.DataFrame:
        """Provide distinct factors for each EIA fuel and equipment column."""
        return pd.DataFrame(
            [
                [code, code, "Source: 1", "Lbs per ton", *range(1, len(names) - 3)]
                for code in ["RC", "MSW"]
            ],
            columns=names,
        )

    monkeypatch.setattr(factors, "download_helper", lambda *args: None)
    monkeypatch.setattr(pd, "read_excel", read_table)
    df = generate()
    for fuel, source in {"SC": "RC", "MSB": "MSW", "MSN": "MSW"}.items():
        rows = df.loc[df["energy_source_code"] == fuel]
        assert {"GT", "ST"} <= set(rows["prime_mover_code"])  # Turbine and boiler paths
        assert set(rows["data_source"]) == {
            f"EIA Electric Power Annual Table {table}: {source}"
        }


def test_factor_loaders_exclude_reference_metadata() -> None:
    """Source strings should stay out of the generator-level emission factor merges."""
    for load in (
        load_data.load_ghg_emission_factors,
        load_data.load_nox_emission_factors,
        load_data.load_so2_emission_factors,
    ):
        assert "data_source" not in load().columns
