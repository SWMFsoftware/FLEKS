"""Shared repository-root locator independent of directory depth."""
import os


def find_repo_root(start=None):
    """Walk upward from *start* until the FLEKS repository root is found.

    Identifies the root by the presence of ``Config.pl`` and ``src/``.
    """
    cur = os.path.abspath(start if start is not None else __file__)
    if os.path.isfile(cur):
        cur = os.path.dirname(cur)
    while True:
        if os.path.isfile(os.path.join(cur, "Config.pl")) and os.path.isdir(
            os.path.join(cur, "src")
        ):
            return cur
        parent = os.path.dirname(cur)
        if parent == cur:
            raise RuntimeError(
                f"Could not locate FLEKS repository root above {start or __file__}"
            )
        cur = parent
