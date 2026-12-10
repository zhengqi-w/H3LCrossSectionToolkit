# Third-party source provenance

`alipwg/AliPWGFunc.h` and `alipwg/AliPWGFunc.cxx` contain the ALICE
AliPWGFunc spectrum functions, attributed in their headers to M. Floris, CERN.
The migration keeps these files byte-identical to the frozen CodeSpace input.
They are compiled with the local ROOT installation, not downloaded at runtime.

The original snapshot does not record an upstream commit or a standalone
license grant for these files. The source hashes are recorded in
`resources/manifest.json`; these hashes identify the imported snapshot, not an
upstream release. Confirm upstream licensing and provenance before public
redistribution. No replacement license is assigned to third-party code here.

ROOT, nlohmann/json, XGBoost, hipe4ml, and other dependencies retain their
upstream licenses and are supplied by the environment rather than copied here.
