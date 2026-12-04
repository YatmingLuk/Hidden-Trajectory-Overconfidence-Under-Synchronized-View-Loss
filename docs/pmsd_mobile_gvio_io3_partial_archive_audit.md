# Mobile-GVIO IO-3: targeted archive read

Checked 2026-12-04. New formally admissible trips: **0**. This closes the previously unplotted IO-3 lead for the **two Shenzhen anchor pairs tested**, not an exhaustive station or licensing determination.

- [Authors' inventory and sensor descriptions](https://github.com/SZU-Rob-IPNP-Lab/Mobile-GVIO-Dataset) and [public Zenodo accession](https://doi.org/10.5281/zenodo.20525157). From the accession JSON, IO-3.zip is 9,060,843,458 bytes. No full archive download.
- Verified HTTP 206 and exact Content-Range for bytes 9060777922–9060843457 (ZIP tail, 65,536 bytes) and 266301–33820732 (32 MiB at the ROS bag member header). Used Python zipfile against a seekable HTTP range reader to read the central directory and CRC-check the smaller ground_truth.txt member. The bag is DEFLATE, so inspected a bounded prefix with streaming raw zlib (not a random seek into the uncompressed bag). ZIP member sizes: ground_truth.txt 622,119 B uncompressed / 266,135 B compressed; io_3.bag 14,346,623,400 B uncompressed / 9,060,576,687 B compressed. 
- Decompressed prefix 49,589,976 bytes. Scanned ROS bag v2 framing (CHUNK 0x05, CONNECTION 0x07, MSG_DATA 0x02); `compression=none` in the inspected chunks. Decoded two status-valid `/gnss0` NavSatFix samples. Both are far from the test locations: minimum approximate distance 17.5 km to Hongling South and 14.0 km to Futian Checkpoint, using approximate station centres and equirectangular distance. These figures are coarse route sanity checks, not geodetic error estimates. The complete local LiDAR-based reference has 5,710 rows, duration 570.97 s and total horizontal path 720.71 m (sum of adjacent Euclidean XY differences). The combination is inconsistent with including either anchor transfer, subject to normal interpretation of the two public GNSS observations. No gate events, mapped truth, clock-bound validation, or other qualifying route proven. 
- No raw participant coordinates, images or full archive published. No model score was generated. Previous four plotted sequence checks: [Shenzhen audit](pmsd_shenzhen_transfer_and_mobile_gvio_audit.md).

```
54c1f0c8bd593cc2d89f3c1bb5d9a8c89e712076b6594275f0119b8adc24e0a2  compressed_archive_tail
9acd8d61b4bfb32441a1e8b711de9705e05fcee146d106b6e12d2f2837c1cb4b  compressed_bag_member_prefix_with_local_header
0453b01fdd6b040e5ca0c773ccee39f8d5d0e7edda6d894b38758940f39eb9b0  decompressed_ground_truth_txt
```
