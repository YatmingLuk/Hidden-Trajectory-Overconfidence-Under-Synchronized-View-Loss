# Measured ML evidence synthesis through F143

## Scope

Use the original English IdeaSpark and technical detail, [approved ML plan](ML_PILOT_PLAN.md), and [alignment decision after F143](ALIGNMENT_REVIEW_F141.md#f143-follow-up-execution-corrected-evidence-bottleneck-unchanged). This table reassembles **existing published scores**, not predictions on a new walk. No model is run, no outcome re-opened, and no fit, threshold, masks, or role is changed.

The Pilot A event is an independently measured, chord-projected midpoint at or behind the constant-speed midpoint. Coarse, synchronized-rich and shifted-rich share the same target within a sign; each rich arm nests in the common coarse input. The two rich arms are not nested in each other. Lower Brier and log loss are better; rich minus coarse below zero means restored observations improve the paired proper score. Counts describe windows within one physical walk per study, with the same windows used for both signs. They are not independent acquisitions or participant-level replicates.

| Evidence and unit | Forecast skill versus a simple comparator | Gain from restoration or allocation | What it answers |
|---|---|---|---|
| **Pilot A, [F134](F134.md)**: one instrumented Vienna forest walk, nine windows (lower/higher contexts 7/2) | Coarse Brier **0.20864 / 0.21576** (earlier/later); rich **0.20716–0.21559**, better than prevalence **0.25232** and endpoint speed **0.23991**; log loss ranks likewise. | Four signed shift × rich-arm Brier differences range **−0.00237 to −0.00017** pooled within this walk. Some higher-context comparisons worsen. | Skill existed already before restoration. This run shows small pooled additional value, not how it transports to another setting. |
| **Pilot A, [F135](F135.md)**: one unused natural handheld Hong Kong walk, 12 windows (11/1) | Coarse Brier **0.30452 / 0.30347**; rich **0.30308–0.30534**, worse than prevalence **0.24515** but better than endpoint speed **0.32853**. Both rankings survive the registered clock perturbations and log loss ranks likewise. | Brier differences range **−0.00040 to +0.00158**; three of four worsen and later-shift synchronized-rich improves. Log loss has the same per-arm signs. Contextual probability revisions are all below **0.24 percentage points** in magnitude. | Forecast ranking versus prevalence reverses across the two walks, already at coarse input. Small revisions and one beneficial restoration arm coexist with worse probability skill than prevalence on this walk. |
| **Pilot B, [F122](F122.md)**: one previously scored Hong Kong handset walk, 83 matched windows at the same center | At **3.442 m mean full width**, constant width covers **25/83**, proper interval score **101.11**; quality allocation covers **17/83**, score **105.78** (lower is better). | Quality minus constant: **−8 covered windows** (−9.64 percentage points), **+4.67** interval score, unchanged mean width and 6.358 m center MAE. Unrestricted quality width is **119.36 m**, held separately. | Width redistribution at this fixed budget loses on this walk. Keep the constant comparator and the original frozen candidate; the unrestricted result answers a different width trade-off. |

### Next discriminating result

A new complete naturally held handset walk with both frozen contexts supported and an independently timed same-take reference is the next paid-off experiment. Report the two Pilot A comparisons on identical windows with signs retained, then the contextual revision diagnostic. A restored arm that improves over coarse but still loses to prevalence would isolate a useful observation increment without solving predictive transfer. A coarse model already better than prevalence with negligible restoration would instead place the skill before the intervention. A first qualifying actual outdoor street-transfer pair would be a separate, descriptive original-card result; it does not need the Pilot A context floor or a second city.

## Acquisition check

**No new admitted trip.** A focused OpenAI Responses API check from the authorized terminal completed with GPT-5.4, high reasoning, a 50,000 output-token allowance, and no truncation (39,072 input / 6,050 output tokens, of which 4,929 were reasoning tokens). It identified no newly scoreable public take; it suggested inspecting two named WHU–Baidu walking-batch manifests. The search answer was used to direct the checks, not as evidence of data availability.

- **[WHU–Baidu Wuhan walking batches](https://github.com/curlyVero/WHU-Baidu-Dataset):** verified the complete public tree and the 24 asset names in [release v1.0.0](https://github.com/curlyVero/WHU-Baidu-Dataset/releases/tag/v1.0.0). Both walking batch folders contain a collection photo and a log manifest; their archive assets are 172,303,865 and 94,188,892 bytes. The manifests name phone/watch GNSS logs, but no independently acquired position-reference companion or same-take clock join. The top-level README routes truth questions to the authors. Different log timestamps in a batch are not by themselves evidence of simultaneous acquisitions. The documented contents and public asset inventory do not justify downloading the bulk data for Pilot A. No claim is made about uninspected payload or private files.
- **[Deusto pace study](https://www.mdpi.com/1424-8220/26/2/431):** original methods describe the phone/receiver setup and a shared GNSS time basis. The documented release route is to request data from the authors; no public original attachment or continuous mixed-pace take with independently linked reference was located.
- **[Hacettepe walking study](https://www.mdpi.com/2076-3417/15/23/12796):** original paper describes a 688 s campus walk with phone GNSS, an external camera/IMU rig and an RTK receiver. Its data statement describes access by request after the planned extended studies, not an open same-take archive. No public raw attachment was verified.

A targeted search of the available connected mailbox returned no matching dataset replies or outgoing threads; this is not a check of every account or a new finding about author permission. No outreach or second paid API request. No new same-take companion was found for the established street-transfer material, so the first-pair field decision remains open rather than substituting another route video's timestamps. Do not expand a closed optical or rig track on the basis of these near-matches. The [WHU public manifest audit](../../results/pedroam_calibration/F145_whu_companions.json) records identities and scope.

## Reproduction

```sh
python scripts/pedroam_calibration/f145_synthesis/evidence.py results/pedroam_calibration /tmp/f145.json
cmp /tmp/f145.json results/pedroam_calibration/F145_evidence_synthesis.json
```

The [machine-readable table](../../results/pedroam_calibration/F145_evidence_synthesis.json) contains all four signed restoration contrasts per Pilot A acquisition, separate probability revisions in percentage points, exact baseline and interval scores, and three source aggregate SHA-256 values. No raw participant data or private correspondence is included.
