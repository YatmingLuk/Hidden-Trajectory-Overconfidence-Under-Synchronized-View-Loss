# Complete six-day SHL preview transition screen

The [frozen extension](shl_preview_screen_protocol.md) covered all six
original preview dates for users 2 and 3, using the original separated
recordings from the [research publisher](http://www.shl-dataset.org/download/#shldataset-preview)
rather than interleaving timestamps. This extended the
[one-day availability pilot](shl_availability_pilot.md). Exact ranges
read 8,023,933 bytes across the two archives (including central
directories); every extracted file passed the ZIP CRC. Source: Gjoreski
et al., [IEEE Access, 2018](https://doi.org/10.1109/ACCESS.2018.2858933).
Nonprofit research use, aggregate counts only.

- Thirteen subway-label runs appeared on two of six participant-days.
  All 26 adjacent label intervals were unknown, as opposed to known
  walking or stillness. **No strict walking-to/from-subway boundaries**
  qualified. These are boundaries of the coarse labels, not confirmed
  boarding or alighting times.
- Allowing an intervening unknown interval up to two minutes, **seven
  candidate boundaries** (two entries and five exits) qualified on
  one participant-day. All had matched ordinary-walking controls and
  both sensor sides were timestamp-bracketed. Counts do not imply seven
  transfers or independent dropout events.

| Handheld record type | Candidate 24 s windows with zero arrivals | Matched walking controls with zero arrivals | Candidate/control share the same empty inter-arrival gap | Distinct empty candidate gaps |
| --- | ---: | ---: | ---: | ---: |
| Valid location | 3/7 | 3/7 | 3 | 1 |
| Satellite-positive GNSS status | 3/7 | 3/7 | 3 | 1 |
| Any GNSS status row | 0/7 | 0/7 | 0 | 0 |

No pair was discordant on empty-window status. In this dataset the
large absence is not attributable specifically to the candidate
transitions: matched walking controls fall inside the same gap.
The longest observed inter-arrival was approximately 62 minutes,
not a certified hardware blackout. Repeated windows do not create
independent missingness episodes. The processed-movement release
does not establish native inertial availability, and there is no
independent spatial target or strict same-name public-street transfer
annotation. These two checks are therefore insufficient for testing
synchronized natural sensor loss, not evidence that it never occurs.

```sh
OPENBLAS_NUM_THREADS=1 python -m scripts.shl_preview_screen \
  /tmp/shl-six-input /tmp/shl_preview_screen.json
OPENBLAS_NUM_THREADS=1 python -m unittest discover -s tests -v
```

[Reproducible aggregate results and member hashes](../results/shl_preview_screen.json).
