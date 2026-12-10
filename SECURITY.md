# Security Policy

## Supported version

Security and data-integrity fixes are currently made against the ARKHE 0.7
development branch. It is not a stable or independently audited release.

## Reporting a problem

Until a public security contact is published, report suspected vulnerabilities privately to the repository owner. Do not open a public issue containing unpublished sequence data, personal information, credentials, access tokens, private server paths, or embargoed results.

Include the ARKHE version, operating system, Python version, command, error code, and the smallest non-sensitive reproduction possible. Remove biological data and credentials from logs before sharing them.

ARKHE does not require elevated privileges for normal analysis and must not silently modify the system environment. Treat any request for `sudo`, credential disclosure, or writes outside the selected project/configuration directories as suspicious.
