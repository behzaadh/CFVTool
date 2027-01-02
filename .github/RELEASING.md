# How to publish a release

The workflow [release.yml](workflows/release.yml) builds and tests the Python packages and the C++ zip files on the computers of GitHub. It starts when you push a tag such as `v1.0.0`. Then it uploads the Python packages to [PyPI](https://pypi.org), so that `pip install cfvtool4py` works, and prepares a release on GitHub with all files.

## Once: allow GitHub to upload to PyPI

You need no password or token in the repository. PyPI accepts the uploads of this workflow if you register it:

1. Create an account on [pypi.org](https://pypi.org/account/register/) and switch on two-factor authentication.
2. Open [Publishing](https://pypi.org/manage/account/publishing/) in your account and add a new pending publisher for GitHub:

   | Field | Value |
   |---|---|
   | PyPI Project Name | `cfvtool4py` |
   | Owner | `behzaadh` |
   | Repository name | `CFVTool` |
   | Workflow name | `release.yml` |
   | Environment name | `pypi` |

3. For trials, do the same on [test.pypi.org](https://test.pypi.org/account/register/), which has separate accounts, with the environment name `testpypi`.

The name `cfvtool4py` is yours only after the first upload.

GitHub creates the two environments when the workflow runs for the first time. To confirm every upload to PyPI yourself, create the environment `pypi` before, in **Settings → Environments**, and add yourself as a required reviewer.

## Trial without publishing

1. Push your changes to `main`.
2. On GitHub, open **Actions → Release packages → Run workflow**. Tick the box to upload the Python packages to TestPyPI as well.
3. When all jobs are green, download the packages at the bottom of the page of the run and try them.

The package of TestPyPI is installed with:

```bash
python -m pip install --index-url https://test.pypi.org/simple/ --extra-index-url https://pypi.org/simple/ cfvtool4py
```

TestPyPI accepts each version only once. For a second trial of the same version, leave the box empty.

## Release

1. Set the new version in the line `project(CFVTool VERSION ...)` of [CMakeLists.txt](../CMakeLists.txt). The Python package takes it from there. The first release can keep 1.0.0.
2. Commit and push this change, and wait until the other workflows are green.
3. Push a tag with the same version:

   ```bash
   git tag v1.0.0
   git push origin v1.0.0
   ```

4. When the workflow has finished, open **Releases** on GitHub, check the text and the files of the draft, and click **Publish release**. The link to the latest release in the README works from then on.
5. Follow the [instructions for users](https://behzaadh.github.io/CFVTool/getting_started/ready_packages.html) once on a computer without CFVTool.

A version on PyPI can't be changed or uploaded again, even if you delete it. If something is wrong, correct it and release the next version, for example 1.0.1. On the page of the project on PyPI you can *yank* the wrong version, so that pip doesn't choose it any more.

If a job fails before the upload to PyPI, nothing was published. Correct the error, delete the tag with `git push origin :v1.0.0` and `git tag -d v1.0.0`, and push it again.
