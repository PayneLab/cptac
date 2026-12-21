"""Offline unit tests for URL-encoded filenames and file-list bounds in download_tools."""

from hashlib import md5
from unittest.mock import patch

import pandas as pd
import pytest

from cptac.tools import download_tools


def _fake_download_chunk(payload: bytes):
    def _impl(url, start, end, file_path, pbar=None):
        with open(file_path, "rb+") as fh:
            fh.seek(start)
            chunk = payload[start : end + 1]
            fh.write(chunk)
            if pbar is not None:
                pbar.update(len(chunk))
    return _impl


def test_get_data_handles_percent_encoded_space_in_filename(tmp_path):
    """Regression test for issue #80: COAD mapping filename contains a space (%20 in Zenodo URL)."""
    payload = b"PK\x03\x04fake-xlsx-content-for-coad-mapping"
    key = "umich-coad-mapping-CRC_Prospective sample info.xlsx"
    encoded_url = (
        "https://zenodo.org/api/records/8394329/files/"
        "umich-coad-mapping-CRC_Prospective%20sample%20info.xlsx/content"
    )
    fake_repo = {"files": [{"key": key, "size": len(payload), "links": {"self": encoded_url}}]}

    out_dir = tmp_path / "umich-coad"
    out_dir.mkdir(parents=True)
    rel_out = "umich-coad/CRC_Prospective sample info.xlsx"

    with (
        patch.object(download_tools, "DATA_DIR", str(tmp_path)),
        patch.object(download_tools, "fetch_repo_data", return_value=fake_repo),
        patch.object(download_tools, "download_chunk", side_effect=_fake_download_chunk(payload)),
    ):
        result = download_tools.get_data(encoded_url, rel_out, num_threads=4)

    assert result == rel_out
    assert (tmp_path / rel_out).read_bytes() == payload


def test_download_reaches_last_file_in_repo_listing(tmp_path):
    """Ensure download() does not skip the final element of repo_data['files']."""
    payload = b"last-file-in-zenodo-record-bytes"
    key = "umich-coad-mapping-CRC_Prospective sample info.xlsx"
    encoded_url = (
        "https://zenodo.org/api/records/8394329/files/"
        "umich-coad-mapping-CRC_Prospective%20sample%20info.xlsx/content"
    )
    fake_repo = {
        "files": [
            {"key": "other-file.tsv.gz", "size": 10, "links": {"self": "https://zenodo.org/api/records/8394329/files/other-file.tsv.gz/content"}},
            {"key": key, "size": len(payload), "links": {"self": encoded_url}},
        ]
    }
    fake_index = pd.DataFrame([{"description": "umich-coad-mapping", "filename": key, "checksum": md5(payload).hexdigest()}])

    with (
        patch.object(download_tools, "DATA_DIR", str(tmp_path)),
        patch.object(download_tools, "fetch_repo_data", return_value=fake_repo),
        patch.object(download_tools, "download_chunk", side_effect=_fake_download_chunk(payload)),
        patch.object(download_tools.cptac, "INDEX", fake_index),
    ):
        ok = download_tools.download("coad", "umich", "mapping", "CRC_Prospective sample info.xlsx")

    assert ok is True
    assert (tmp_path / "umich-coad" / "CRC_Prospective sample info.xlsx").read_bytes() == payload
