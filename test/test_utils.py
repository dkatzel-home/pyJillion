import pytest

from pyjillion.utils import open_file


@pytest.mark.parametrize("suffix", ["", ".gz", ".gzip"])
def test_open_file_supports_raw_and_gzip_files(tmp_path, suffix):
    path = tmp_path / f"test{suffix}"

    with open_file(f"{path}", mode="wt") as file:
        file.write("contents")

    with open_file(f"{path}", mode="rt") as file:
        assert file.read() == "contents"
