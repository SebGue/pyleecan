"""Data of the tests, and the paths of the tests."""

from pathlib import Path

TEST_DATA_DIR = Path(__file__).resolve().parent.as_posix()
"""Folder of the data of the tests"""
TEST_DIR = Path(TEST_DATA_DIR).parent.as_posix()
"""Folder of the tests"""
REPO_DIR = Path(TEST_DIR).parent
"""Root of the repository (src, tests, tools)"""
