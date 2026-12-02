# Public-release audit

**Decision. Keep the existing repository private.** The repository's reachable history retains an explicitly private upstream draft and contains local machine paths and a historical Git identity beyond the designated research contact. Public exposure of the HERMES draft would require separate authorization. History sanitization would require an approved backup and explicit authorization. No visibility or history rewrite was performed.

## Scope and evidence

The initial authenticated inventory found one branch, main, eight reachable commits, no tags or releases, no pull refs, and zero workflow artifacts. The Git object walk examined 1,182 paths before recursing into archives, PDF text and binary metadata. Gitleaks 8.30.1 scanned every reachable baseline commit and the staged release change, reporting zero findings in both passes. A second scan examined the reachable blobs and their archive members, plus all four retrievable Actions logs and the commit identity fields. It found no direct credential signatures. Raw audit logs and private values remain outside the research artifacts. The manuscript contact and ORCID were retained by request.

| Gate | Finding |
|---|---|
| Credentials and secrets | Automated credential scans returned no findings in the inspected baseline. Filename and secondary content checks included environment, archive, and metadata candidates. |
| Private collaboration material | A HERMES upstream draft is reachable in Git history. This review found no plaintext private IceCube correspondence in scanned objects or hosted logs. |
| Personal and machine information | Historical Git metadata, native logs and CI logs contain identifiers or local path details unrelated to scientific reconstruction. The curated reviewer archive uses relative recipes and excludes historical logs with person-specific paths. |
| Redistribution | The existing tree includes historical LHAASO spectrum transcriptions and products derived from survey masks and third-party input banks. The arXiv releases grant arXiv distribution permission, and file-specific downstream redistribution clearance remains unresolved. The original-software license needs the author's decision. Upstream licenses and attribution are documented. [Third-party notices](../THIRD_PARTY_NOTICES.md) |
| Reference figures | The research release uses original data-generated plots and links to the primary papers. Cached reference-paper renderings and montage collections are outside the repository and release packages. |
| Visibility | The private project is preserved pending permission and remediation. The final GitHub release assets inherit private access. |

Before a visibility change, determine which historical identifiers and artifacts may be released, confirm or replace the pending third-party copies with acquisition and checksum references, and select a license for the original software. If restricted content needs removal from history, create and verify a private backup and obtain explicit approval for the rewrite. An audit of the exact proposed public refs and hosted assets is required before any visibility change.

The manuscript was prepared for author review. No editorial submission or publication of the upstream draft took place.
