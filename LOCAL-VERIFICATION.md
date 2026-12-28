# Local verification

Run checks on local hardware. Do not enable GitHub Actions, hosted jobs, artifact uploads or paid storage without explicit approval. Keep scripts, compact results, certificates and reproduction steps in version control. Earlier instructions referring to hosted checks are historical.

## Getting started

Use a disposable local checkout with the project dependencies installed. Run these initial checks from the repository root. Review resource requirements before starting longer computations.

```sh
set -e
python3 scripts/verify_glazer_critical.py
python3 scripts/check_capacity_bracket.py
python3 scripts/check_global_domain.py
```

## Reproducing additional checks

The archived recipes below record exact dependency versions where pinned, test selections and build options. Use the relevant local commands with the indicated working directories. Omit runner setup, credentials, publication, repository writes and artifact uploads. Keep outputs locally and compare them with the checked-in references.

- [verification.yml](https://github.com/long-mathematics/deterministic-von-neumann-fair-extractor/blob/af9c22d2489f2d078a573945041d123a9e800fc7/.github/workflows/verification.yml)
