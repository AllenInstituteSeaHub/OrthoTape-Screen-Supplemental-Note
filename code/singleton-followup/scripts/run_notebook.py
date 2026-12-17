"""Execute one pipeline notebook and save the executed copy as HTML.

Used by the Snakefile; each rule calls this once for its notebook.

    python scripts/run_notebook.py <notebook.ipynb> <output.html>

The notebook runs with the current directory (code/singleton-followup/) as its working directory,
because all paths in the notebooks are relative to it. The notebook file itself is not modified.
If a cell fails, the partly executed notebook is saved next to the output as <name>.failed.html
(Snakemake deletes the outputs of failed jobs) and the script exits with status 1.
"""

import os
import sys
import time

import nbformat
from nbclient import NotebookClient
from nbclient.exceptions import CellExecutionError
from nbconvert import HTMLExporter


def write_html(nb, path):
    body, _ = HTMLExporter().from_notebook_node(nb)
    with open(path, "w", encoding="utf-8") as f:
        f.write(body)


def main(notebook_path, html_path):
    failed_path = html_path[: -len(".html")] + ".failed.html"
    os.makedirs(os.path.dirname(html_path) or ".", exist_ok=True)

    nb = nbformat.read(notebook_path, as_version=4)
    client = NotebookClient(
        nb, timeout=None, kernel_name="python3", resources={"metadata": {"path": os.getcwd()}}
    )

    start = time.time()
    print(f"Running {notebook_path}", flush=True)
    try:
        client.execute()
    except CellExecutionError as e:
        write_html(nb, failed_path)
        print(str(e), file=sys.stderr)
        print(f"FAILED after {(time.time() - start) / 60:.1f} min. "
              f"Executed notebook saved to {failed_path}", file=sys.stderr)
        sys.exit(1)

    write_html(nb, html_path)
    if os.path.exists(failed_path):
        os.remove(failed_path)
    print(f"Done in {(time.time() - start) / 60:.1f} min. Saved {html_path}", flush=True)


if __name__ == "__main__":
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    main(*sys.argv[1:])
