from smart_open import open

def open_file(path: str, mode: str = "rt"):
    """
    Open a file for reading, supporting local files, compressed files and S3 paths.

    Args:
        path (str): The path to the file. Can be a local file path or an S3 path (e.g., s3://bucket/key).

    Returns:
        file object: A file-like object that can be used to read the contents of the file.
    """
    return open(path, mode=mode)