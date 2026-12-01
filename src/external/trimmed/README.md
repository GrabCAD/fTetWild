# Compact dependencies

These are bundled dependencies for fTetWild. libigl and Geogram are reduced
to the parts needed by this project; they do not provide the full upstream
APIs or optional features.

* libigl: `45cfc79fede992ea3923ded9de3c21d1c4faced1`
* Eigen: `cf794d3b741a6278df169e58461f8529f43bce5d`
* libigl predicates: `5a1d2194ec114bff51d5a33230586cafb83adc86`
* Geogram: `b613750341a6cdd31ae8df80ecfc26ac7ca1a6ad`

The libigl copy contains the transitive source/header includes used by
fTetWild, its tests and the exact-envelope source, plus complete Eigen source
and predicates.
The Geogram copy keeps the library and build inputs but omits applications,
graphics, and disabled optional third-party modules. Upstream license files
and notices are retained in the corresponding trees.

The copied Geogram CMake files omit unused parameterization, xatlas, Poisson
reconstruction, independent mesh and image processing tools, optional
TetGen/Triangle adapters, gzip-stream wrappers, and unused zlib convenience
functions. The input/output and geometry functions used by fTetWild remain.

When fTetWild adds dependency APIs or updates a pinned version, review and
update the copies and their transitive includes, then rebuild and test all
supported configurations. The compact copies are not substitutes for the full
upstream development kits.
