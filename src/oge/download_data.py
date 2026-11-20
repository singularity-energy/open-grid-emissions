from typing import Optional
import fsspec
import functools
import gzip
import os
import re
import requests
import shutil
import tarfile
import zipfile

from oge.filepaths import (
    downloads_folder,
    data_folder,
    get_pudl_build_version,
)
from oge.logging_util import get_logger
from oge.constants import (
    current_early_release_year,
    earliest_eia930a_year,
    latest_eia930a_year,
    latest_validated_year,
)

logger = get_logger(__name__)


def download_helper(
    input_url: str,
    download_path: str,
    output_path: Optional[str] = None,
    requires_unzip: bool = False,
    requires_untar: bool = False,
    requires_gzip: bool = False,
    should_clean: bool = False,
    chunk_size: int = 1024,
) -> bool:
    """Downloads a file or archive and optionally unzips/untars/copies it to a
    destination.

    Args:
        input_url (str): where to download data from.
        download_path (str): an absolute filepath to download to.
        output_path (Optional[str], optional): the final destination where the
            downloaded data should end up. Defaults to None.
        requires_unzip (bool, optional): should we unzip the file after downloading.
            Defaults to False.
        requires_untar (bool, optional): should we untar the file after downloading.
            Defaults to False.
        requires_gzip (bool, optional): should we un-gzip the file after downloading.
        Defaults to False.
        should_clean (bool, optional): should we delete the temporary downloaded file
            when finished. Defaults to False.
        chunk_size (int, optional): he chunk size for downloading. Defaults to 1024.

    Raises:
        requests.HTTPError: if the request for `input_url` fails.
        ValueError: if `requires_unzip` is True and `output_path` is None.
        ValueError: if `requires_untar` is True and `output_path` is None.
        ValueError: if `requires_gzip` is True and `output_path` is None.

    Returns:
        bool: whether the file was downloaded (it might be skipped if found).
    """
    # If the file already exists, do not re-download it.
    final_destination = output_path if output_path is not None else download_path
    if os.path.exists(final_destination):
        logger.info(f"{final_destination.split('/')[-1]} already downloaded, skipping.")
        return False

    # Otherwise, download to the file in chunks.
    logger.info(f"Downloading {final_destination.split('/')[-1]}")
    r = requests.get(input_url, stream=True)
    # raise an error if the request failed, so that an error page is not saved in
    # place of the requested file
    r.raise_for_status()
    with open(download_path, "wb") as fd:
        for chunk in r.iter_content(chunk_size=chunk_size):
            fd.write(chunk)
    # Optionally unzip the downloaded file.
    if requires_unzip:
        if output_path is None:
            raise ValueError("Unzipping requires an output_path destination.")
        with zipfile.ZipFile(download_path, "r") as zip_to_unzip:
            zip_to_unzip.extractall(output_path)
    # Optionally un-tar the downloaded file.
    elif requires_untar:
        if output_path is None:
            raise ValueError("Extracting a tar requires an output_path destination.")
        with tarfile.open(download_path) as tar:
            tar.extractall(output_path)
    elif requires_gzip:
        if output_path is None:
            raise ValueError("Extracting a gzip requires an output_path destination.")
        with gzip.open(download_path, "rb") as f_in:
            with open(output_path, "wb") as f_out:
                shutil.copyfileobj(f_in, f_out)
    # If the user didn't ask for unzip/untar, but specified a different output_path,
    # copy the downloaded file to there.
    elif output_path is not None and output_path != download_path:
        shutil.copy(download_path, output_path)
    # Finally, optionally clean up the downloaded temporary file.
    if should_clean and output_path != download_path:
        os.remove(download_path)
    return True


def download_pudl_data(source: str = "aws", build: str = get_pudl_build_version()):
    """Downloads the pudl database. OGE currently supports two sources: zenodo and aws
    (i.e. nightly builds). For more information about data sources see:
    https://catalystcoop-pudl.readthedocs.io/en/latest/data_access.html#data-access

    Zenodo provides stable, versioned data based on the output of the `main` branch of
    pudl but is updated less freqently. The most recent version can be found at:
    https://catalystcoop-pudl.readthedocs.io/en/latest/data_access.html#zenodo-archives

    As of 12/2/2023, the most recent zenodo data was PUDL Data Release v2022.11.30.

    AWS source downloads data from the Catalyst's AWS Open Data Registry. This
    data is updated nightly based on the most recent `dev` branch of pudl so is less
    stable.

    Args:
        source (str, optional): where to download pudl from, either 'aws' or 'zenodo'.
            Defaults to 'aws'.
        build (str): whether to download the "stable" or "nightly" build

    Raises:
        ValueError: if `build` is neither 'stable' or 'nightly'.
        ValueError: if `source` is neither 'aws' or 'zenodo'.
    """
    if build not in ["stable", "nightly"]:
        raise ValueError(f"pudl build must be 'stable' or 'nightly', not {build}")
    os.makedirs(downloads_folder(f"pudl/{build}"), exist_ok=True)

    if source == "aws":
        # download the pudl sqlite database
        if not os.path.exists(downloads_folder(f"pudl/{build}/pudl.sqlite")):
            # download the marker file that identifies the PUDL build (see
            # `get_pudl_release()`). It is only used for logging, so a missing marker
            # should not stop the download.
            s3 = fsspec.filesystem("s3", anon=True)
            marker = find_pudl_build_marker(s3, f"pudl.catalyst.coop/{build}")
            if marker is None:
                logger.warning(
                    f"No PUDL build marker found in s3://pudl.catalyst.coop/{build}, "
                    "so the PUDL release will be logged as unknown."
                )
            else:
                s3.get(marker, downloads_folder(f"pudl/{build}/"))
            output_filepath = downloads_folder(f"pudl/{build}/pudl.sqlite")
            pudl_db_url = f"https://s3.us-west-2.amazonaws.com/pudl.catalyst.coop/{build}/pudl.sqlite.zip"
            download_helper(
                pudl_db_url,
                download_path=output_filepath + ".zip",
                output_path=output_filepath,
                requires_unzip=True,
                should_clean=True,
            )
            # move the sqlite file from the folder it was extracted into
            os.makedirs(downloads_folder(f"pudl/{build}/tmp"), exist_ok=True)
            shutil.move(
                src=(output_filepath + "/pudl.sqlite"),
                dst=downloads_folder(f"pudl/{build}/tmp/pudl.sqlite"),
            )
            os.rmdir(output_filepath)
            shutil.move(
                downloads_folder(f"pudl/{build}/tmp/pudl.sqlite"), output_filepath
            )
            os.rmdir(downloads_folder(f"pudl/{build}/tmp"))
        logger.info(
            f"Using PUDL {get_pudl_release(build, downloads_folder(f'pudl/{build}'))}"
        )

        # download the epacems and epamats hourly emissions parquet files
        for table in [
            "core_epacems__hourly_emissions",
            "core_epamats__hourly_emissions",
        ]:
            if not os.path.exists(downloads_folder(f"pudl/{build}/{table}.parquet")):
                download_helper(
                    f"https://s3.us-west-2.amazonaws.com/pudl.catalyst.coop/{build}/{table}.parquet",
                    download_path=downloads_folder(f"pudl/{build}/{table}.parquet"),
                )

        # download the EIA-930 parquet files
        eia930_tables = [
            "core_eia930__hourly_interchange",
            "core_eia930__hourly_net_generation_by_energy_source",
            "out_eia930__hourly_operations",
        ]
        for table in eia930_tables:
            eia930_parquet_url = f"https://s3.us-west-2.amazonaws.com/pudl.catalyst.coop/{build}/{table}.parquet"
            if not os.path.exists(downloads_folder(f"pudl/{build}/{table}.parquet")):
                output_filepath = downloads_folder(f"pudl/{build}/{table}.parquet")
                download_helper(
                    eia930_parquet_url,
                    download_path=output_filepath,
                )
    elif source == "zenodo":
        # NOTE: This is the most recent available version as of 12/2/2023
        zenodo_url = "https://zenodo.org/record/7472137/files/pudl-v2022.11.30.tgz"

        # get the version number
        pudl_version = zenodo_url.split("/")[-1].replace(".tgz", "")

        # if the pudl data already exists, do not re-download
        if os.path.exists(downloads_folder("pudl_zenodo")):
            pudl_version_file = downloads_folder("pudl_zenodo/pudl_version.txt")
            with open(pudl_version_file, "r") as f:
                existing_version = f.readlines()[0].replace("\n", "")
            if pudl_version == existing_version:
                logger.info("Most recent PUDL Zenodo archive already downloaded.")
                return
            else:
                logger.info("Downloading new version of pudl")
                shutil.rmtree(downloads_folder("pudl_zenodo"))

        download_pudl_from_zenodo(zenodo_url, pudl_version)
    else:
        raise ValueError(
            f"{source} is an invalid option for `source`. Must be 'aws' or 'zenodo'."
        )


# e.g. "stable-2026-10-14-1552-90561c620-v2026-10-0": build type, build date and time,
# git commit and git ref (release tag or branch)
PUDL_BUILD_MARKER = re.compile(
    r"^(?P<kind>[a-z]+)-(?P<date>\d{4}-\d{2}-\d{2})-(?P<time>\d{4})"
    r"-(?P<commit>[0-9a-f]+)-(?P<ref>.+)$"
)


def find_pudl_build_marker(fs: fsspec.AbstractFileSystem, path: str) -> str | None:
    """Finds the marker file that identifies the PUDL build in a folder.

    Each PUDL build writes a marker file to its S3 directory, e.g.
    "stable-2026-10-14-1552-90561c620-v2026-10-0". The first part is usually the
    build's name ("stable" or "nightly") but not always: PUDL has deployed builds of
    its `main` branch to the stable folder with a "branch-..." marker. Any marker is
    therefore accepted, and if there are several, the most recently built one is used.

    Args:
        fs (fsspec.AbstractFileSystem): the file system that contains `path`.
        path (str): the folder that contains the build's data.

    Returns:
        str | None: the path of the marker file, or None if there is none.
    """
    markers = {}
    for file in fs.ls(path, detail=False):
        match = PUDL_BUILD_MARKER.match(os.path.basename(file.rstrip("/")))
        if match:
            markers[file] = match["date"] + match["time"]
    if not markers:
        return None
    return max(markers, key=markers.get)


@functools.cache
def get_pudl_release(build: str, data_store: str) -> str:
    """Describes the release of a PUDL build.

    The release is read from the build's marker file (see `find_pudl_build_marker()`).
    This file is also downloaded alongside local copies of the PUDL data, so the same
    lookup works for local and S3 data.

    The result is cached for each build and data store, so each is only checked once
    per Python process.

    Args:
        build (str): the PUDL build, "stable" or "nightly".
        data_store (str): the folder or S3 path that contains the build's data, e.g.
            `get_pudl_data_store()`.

    Returns:
        str: e.g. "stable build v2026.10.0 (built 2026-10-14)". If the marker comes
            from a different kind of build, that is noted, e.g. "stable build main
            (built 2026-11-10 by a branch build)".
    """
    fs, path = fsspec.core.url_to_fs(data_store, anon=True)
    marker = find_pudl_build_marker(fs, path) if fs.isdir(path) else None
    if marker is None:
        return f"{build} build (unknown release)"
    match = PUDL_BUILD_MARKER.match(os.path.basename(marker.rstrip("/")))
    release = f"{build} build {match['ref'].replace('-', '.')} (built {match['date']}"
    if match["kind"] != build:
        release += f" by a {match['kind']} build"
    return release + ")"


def download_pudl_from_zenodo(zenodo_url: str, pudl_version: str):
    """Downloads pudl from zenodo.

    Args:
        zenodo_url (str): the zenodo url.
        pudl_version (str): pudl version to download.
    """
    r = requests.get(zenodo_url, params={"download": "1"}, stream=True)
    # specify parameters for progress bar
    total_size_in_bytes = int(r.headers.get("content-length", 0))
    block_size = 1024 * 1024 * 10  # 10 MB
    downloaded = 0
    logger.info("Downloading PUDL data...")
    with open(downloads_folder("pudl.tgz"), "wb") as fd:
        for chunk in r.iter_content(chunk_size=block_size):
            print(
                f"Progress: {(round(downloaded / total_size_in_bytes * 100, 2))}%   \r",
                end="",
            )
            fd.write(chunk)
            downloaded += block_size
        print("Progress: 100.0%")

    # extract the tgz file
    logger.info("Extracting PUDL data...")
    with tarfile.open(downloads_folder("pudl.tgz")) as tar:
        tar.extractall(data_folder())

    # rename the extracted directory to pudl_zenodo
    os.rename(data_folder(pudl_version), downloads_folder("pudl_zenodo"))

    # add a version file
    with open(downloads_folder("pudl_zenodo/pudl_version.txt"), "w+") as v:
        v.write(pudl_version)

    # delete the downloaded tgz file
    os.remove(downloads_folder("pudl.tgz"))


def download_egrid_files():
    """Downloads the egrid excel files from 2018-2023."""
    os.makedirs(downloads_folder("egrid"), exist_ok=True)

    # the 2018 and 2019 data are on a different directory than the newer files.
    egrid_urls = {
        2018: "https://www.epa.gov/sites/default/files/2020-03/egrid2018_data_v2.xlsx",
        2019: "https://www.epa.gov/sites/default/files/2021-02/egrid2019_data.xlsx",
        2020: "https://www.epa.gov/system/files/documents/2022-09/eGRID2020_Data_v2.xlsx",
        2021: "https://www.epa.gov/system/files/documents/2023-01/eGRID2021_data.xlsx",
        2022: "https://www.epa.gov/system/files/documents/2024-01/egrid2022_data.xlsx",
        2023: "https://www.epa.gov/system/files/documents/2025-06/egrid2023_data_rev2.xlsx",
    }

    for year, url in egrid_urls.items():
        filepath = downloads_folder(f"egrid/egrid{year}_data.xlsx")
        download_helper(url, filepath)


def download_raw_eia930(years_to_download: list[int]):
    """Downloads the six month csv files from the EIA-930 website.

    Args:
        years_to_download (list[int]): list of four-digit year numbers to download.
    """
    os.makedirs(downloads_folder("eia930"), exist_ok=True)

    for year in years_to_download:
        if year >= 2018:
            for description in ["BALANCE", "INTERCHANGE"]:
                for months in ["Jan_Jun", "Jul_Dec"]:
                    download_url = f"https://www.eia.gov/electricity/gridmonitor/sixMonthFiles/EIA930_{description}_{year}_{months}.csv"
                    download_filepath = downloads_folder(
                        f"eia930/EIA930_{description}_{year}_{months}.csv"
                    )
                    download_helper(
                        download_url, download_filepath, chunk_size=1024 * 1024
                    )
        else:
            pass


def get_eia930a_year(year: int) -> int:
    """Gets the year of the EIA-930A data to use for a given year.

    If the year is before the earliest year for which EIA-930A data is published,
    the earliest year is returned. If the year is after the latest year for which
    EIA-930A data is published, the latest year is returned.

    Args:
        year (int): a four-digit year.

    Returns:
        int: the year of the EIA-930A data to use for `year`.
    """
    return min(max(year, earliest_eia930a_year), latest_eia930a_year)


def download_raw_eia930a(year: int):
    """Downloads the EIA-930A annual generator inventory file to use for a year (see
    `get_eia930a_year`).

    Each file lists the generators that each BA includes in its EIA-930 data at the end
    of the year.

    Args:
        year (int): a four-digit year.

    Raises:
        FileNotFoundError: if EIA hasn't published the file, which means that
            `latest_eia930a_year` in constants.py is wrong.
    """
    os.makedirs(downloads_folder("eia930a"), exist_ok=True)

    report_year = get_eia930a_year(year)
    download_filepath = downloads_folder(f"eia930a/EIA_930A_{report_year}.xlsx")
    download_url = f"https://www.eia.gov/electricity/930-content/EIA_930A_{report_year}_with%20layout.xlsx"
    # EIA redirects requests for files that don't exist to a web page rather than
    # returning an error, so check that the file exists before downloading it
    if not os.path.exists(download_filepath) and (
        requests.head(download_url, allow_redirects=False).status_code != 200
    ):
        raise FileNotFoundError(
            f"EIA-930A data for {report_year} is not published at {download_url}. "
            "Check `latest_eia930a_year` in constants.py."
        )
    download_helper(download_url, download_filepath)


def download_epa_psdc(psdc_url: str):
    """Downloads the EPA's Power Sector Data Crosswalk.

    Check for new releases at https://github.com/USEPA/camd-eia-crosswalk.

    Args:
        psdc_url (str): the url to the csv file hosted on github
    """
    os.makedirs(downloads_folder("epa"), exist_ok=True)
    filename = psdc_url.split("/")[-1]
    download_path = downloads_folder(f"epa/{filename}")
    download_helper(psdc_url, download_path)


def download_campd_facility(year: int):
    """Downloads the EPA's Clean Air Markets Program Data (CAMPD) facility attributes.

    The file lists every unit that reports to CAMPD in a year, with attributes such as
    unit type, fuel types and emissions controls. See
    https://campd.epa.gov/data/bulk-data-files.

    Args:
        year (int): a four-digit year.
    """
    os.makedirs(downloads_folder("epa"), exist_ok=True)
    download_helper(
        f"https://api.epa.gov/easey/bulk-files/facility/facility-{year}.csv",
        downloads_folder(f"epa/facility-{year}.csv"),
    )


def download_raw_eia923(year: int):
    """Downloads raw EIA-923 data (zip files), and unzips them to the downloads folder.

    Args:
        year (int): a four-digit year.
    """
    if year < 2008:
        os.makedirs(downloads_folder("eia923"), exist_ok=True)
        logger.warning(
            "EIA-923 data is not available before 2008. "
            "Downloading EIA-906/920 files instead"
        )
        download_raw_eia_906_920(year)
    else:
        os.makedirs(downloads_folder("eia923"), exist_ok=True)
        if (year == current_early_release_year) and (
            current_early_release_year != latest_validated_year
        ):
            url = f"https://www.eia.gov/electricity/data/eia923/xls/f923_{year}er.zip"
        else:
            url = f"https://www.eia.gov/electricity/data/eia923/xls/f923_{year}.zip"
        filename = url.split("/")[-1].split(".")[0]
        # use the same filename for the archive, so that early release data can be
        # downloaded once it has been moved to the archive
        archive_url = (
            f"https://www.eia.gov/electricity/data/eia923/archive/xls/{filename}.zip"
        )
        download_filepath = downloads_folder(f"eia923/{filename}.zip")
        output_filepath = downloads_folder(f"eia923/{filename}")
        try:
            download_helper(
                url,
                download_filepath,
                output_filepath,
                requires_unzip=True,
                should_clean=True,
            )
        except Exception:
            download_helper(
                archive_url,
                download_filepath,
                output_filepath,
                requires_unzip=True,
                should_clean=True,
            )


def download_raw_eia_906_920(year: int):
    """Doenloads EIA-906 and EIA-920 forms.
    For years before 2008, the EIA releases Form 906 and 920 instead of 923.

    Args:
        year (int): a four-digit year.

    Raises:
        NotImplementedError: if `year` < 2005 or `year` > 2007.
    """
    if year < 2005 or year > 2007:
        raise NotImplementedError(f"EIA-906/920 data is unavailable for '{year}'.")
    output_folder = f"f906920_{year}"
    download_helper(
        f"https://www.eia.gov/electricity/data/eia923/archive/xls/f906920_{year}.zip",
        downloads_folder(os.path.join("eia923", output_folder + ".zip")),
        downloads_folder(os.path.join("eia923", output_folder)),
        requires_unzip=True,
        should_clean=True,
    )


def download_raw_eia860(year: int):
    """Downloads raw EIA-860 data (zip files), and unzips them to the downloads folder.

    Args:
        year (int): a four-digit year.

    Raises:
        NotImplementedError: if `year` < 2005.
    """
    if year < 2005:
        raise NotImplementedError(f"We haven't tested EIA-860 for '{year}'.")
    os.makedirs(downloads_folder("eia860"), exist_ok=True)
    if (year == current_early_release_year) and (
        current_early_release_year != latest_validated_year
    ):
        url = f"https://www.eia.gov/electricity/data/eia860/xls/eia860{year}ER.zip"
    else:
        url = f"https://www.eia.gov/electricity/data/eia860/xls/eia860{year}.zip"
    filename = url.split("/")[-1].split(".")[0]
    # use the same filename for the archive, so that early release data can be
    # downloaded once it has been moved to the archive
    archive_url = (
        f"https://www.eia.gov/electricity/data/eia860/archive/xls/{filename}.zip"
    )
    zip_filepath = downloads_folder(f"eia860/{filename}.zip")
    output_filepath = downloads_folder(f"eia860/{filename}")
    try:
        download_helper(
            url, zip_filepath, output_filepath, requires_unzip=True, should_clean=True
        )
    except Exception:
        download_helper(
            archive_url,
            zip_filepath,
            output_filepath,
            requires_unzip=True,
            should_clean=True,
        )


def download_raw_eia860m_december(year: int):
    """Downloads the December EIA-860M (Monthly Update to the Annual Electric Generator
    Report) workbook for a year.

    This is used for Puerto Rico generators, which are only reported in EIA-860M.
    PUDL only includes the most recent EIA-860M snapshot of these generators, so we
    use the December file of each year, as eGRID does, until PUDL keeps a history of
    them.

    Args:
        year (int): a four-digit year.
    """
    os.makedirs(downloads_folder("eia860m"), exist_ok=True)
    filename = f"december_generator{year}.xlsx"
    # EIA serves past monthly files from the archive. The non-archive URL redirects to a
    # web page instead of returning an error, so it can't be used as a first attempt.
    download_helper(
        f"https://www.eia.gov/electricity/data/eia860m/archive/xls/{filename}",
        downloads_folder(f"eia860m/{filename}"),
    )


def download_eia_electric_power_annual():
    """Downloads EIA Electric Power Annual uncontrolled emission factors.

    See: https://www.eia.gov/electricity/annual/
    """
    os.makedirs(downloads_folder("eia_electric_power_annual"), exist_ok=True)
    urls = [
        "https://www.eia.gov/electricity/annual/xls/epa_a_01.xlsx",
        "https://www.eia.gov/electricity/annual/xls/epa_a_02.xlsx",
        "https://www.eia.gov/electricity/annual/xls/epa_a_03.xlsx",
        "https://www.eia.gov/electricity/annual/xls/epa_a_04.xlsx",
    ]
    output_filenames = [
        "epa_a_01_so2_uncontrolled_efs.xlsx",
        "epa_a_02_nox_uncontrolled_efs.xlsx",
        "epa_a_03_co2_uncontrolled_efs.xlsx",
        "epa_a_04_nox_reduction_factors.xlsx",
    ]
    for url, output_filename in zip(urls, output_filenames):
        output_filepath = downloads_folder(
            f"eia_electric_power_annual/{output_filename}"
        )
        download_helper(url, output_filepath)
