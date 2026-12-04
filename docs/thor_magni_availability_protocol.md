# THÖR-MAGNI external method gate (not a metro cohort)

Pinned release: [Zenodo 13865754](https://zenodo.org/records/13865754),
CC BY 4.0. Stage below tests S2/S4 admission, not the S7/S9 research
hypothesis. Before scoring any future proposed trial:

1. Verify the released archive's raw sensor categories and count physical
   takes and dates. Capture file classes and same-take keys without exposing
   any identifier values. Acquisition hardware listed in a paper does not
   imply that all raw files are distributed in the pinned public package.
2. For the public LiDAR example, validate the point-cloud properties and
   exact public timestamp-to-QTM correspondence. Check matching scenario
   CSV frame support, separate wearable availability, and the distinction
   between wearer video and robot video. This is an alignment availability
   check, not a spatial accuracy certificate or a tracking result.
3. An admissible external PMSD window additionally needs two physically
   separate raw views of the same target acquired over the window, frame-
   local position observations transformed without the target reference,
   independently obtained endpoints and identity assignment without using
   held-out truth, and raw observations masked before any temporal feature.
   No window can pass by cropping/associating on the hidden QTM target,
   using already fused label paths, or duplicating one view. No training,
   calibration, or field inference from one take/day.
4. Read explicit copyright access and release notes. If robot video or
   broad point-cloud grouping requires outreach, stop that branch here;
   do not substitute participant-mounted video for the robot's observation
   of the same participant. Report what the accessible bundle supports.
