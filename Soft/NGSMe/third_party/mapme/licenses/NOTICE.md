# External suffix array builder

MapMe embeds a separately executed Linux x86-64 pSAscan helper. The complete
algorithm source and original license are in `psascan/` (upstream version
0.1.1, Dominik Kempa and Juha Kärkkäinen, commit
`d206aea99e0fe2130fcd0f726f1e0acb7699ebd6`). The helper statically links
`libdivsufsort` and `libdivsufsort64` from Yuta Mori's commit
`82b01f764e342f1858d4473c17b56844aac9c12d`. Their license is in
`divsufsort/COPYING`. Generated platform headers in `generated/` are configured
for Linux x86-64 from the pinned libdivsufsort templates. The build uses
`build-sorter.sh` with explicit baseline instruction set and one OpenMP worker.

The Rust FM decoder and search use the source of Genedex 0.2.2 in
`../vendor/genedex/`, commit `4c16b1f4cdb702f41a8b933935e2e6f251a0e058`.
Local construction extensions accept the dense DNA text and checked suffix
coordinates. Upstream MIT and Apache-2.0 license texts accompany the source.
