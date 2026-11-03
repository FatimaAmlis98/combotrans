# Security policy

* Report vulnerabilities privately to the repository owner (do not open public issues).
* Secrets are read from environment variables only (`.env.example` lists them); `.env` is
  git-ignored.
* The API limits upload size and file types, sanitises names, restricts downloads to the
  data directory and never returns environment values.
* ComboTrans is not designed for patient data; do not upload identifiable health data.
* External APIs are accessed read-only without credentials.
