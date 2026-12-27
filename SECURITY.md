# Security Policy

## Supported versions

Security fixes are applied to the latest released minor line.

| Version | Supported |
| --- | --- |
| 0.3.x | Yes |
| < 0.3.0 | No |

This package is a mathematical library. In-scope reports include issues that
could cause unexpected code execution, denial of service through crafted
inputs that the public API is expected to reject safely, dependency
vulnerabilities that affect this package, or leakage of data that a caller
did not intend to expose. Incorrect mathematical results are bugs; report
those with the bug form unless they also have a security impact.

## Reporting a vulnerability

Please do not open a public GitHub issue, pull request, or discussion for a
suspected vulnerability.

Preferred channel: GitHub Private Vulnerability Reporting.

1. Open the repository Security tab.
2. Choose **Report a vulnerability**, or go to
   <https://github.com/salmonsnare/tutte-poly-salmon/security/advisories/new>.
3. Include the affected version, a description of the impact, and a minimal
   reproduction if you can share one privately.

If Private Vulnerability Reporting is unavailable, email the maintainer at
sakesnare@gmail.com, the contact address listed in `pyproject.toml`. Use a
subject line that starts with `SECURITY`.

Include:

- Package version and Python version
- A description of the issue and its impact
- Steps to reproduce
- Any suggested fix, if you have one

## Response timeline

This is a volunteer project with a single maintainer.

- Acknowledgement: within 7 days of the report when possible
- Initial assessment and next-step update: within 14 days when possible
- Fix and coordinated disclosure: timed to the severity of the issue

You will be told whether the report is accepted, needs more information, or
is out of scope. Please give the maintainer a chance to release a fix before
any public disclosure.

## After a fix

Accepted vulnerabilities are fixed on the supported version line. Release
notes and `CHANGELOG.md` will record the security fix. Credit is given to
the reporter unless anonymity is requested.
