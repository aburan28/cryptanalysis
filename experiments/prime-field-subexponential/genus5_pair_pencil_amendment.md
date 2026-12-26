# Genus-five finite control amendment v1.1

The v1 source was frozen and pushed at `f996be7e6e` before launch. The first exact protocol command exited 1 before evaluating any pair: the zero square-coordinate solution produced the all-zero vector, and `normalize` correctly rejected it as a projective point. The output JSON is empty. The traceback is retained in `genus5_pair_pencil_control_run1.status`.

Version 1.1 skips this one invalid projective vector and changes no field, curve, pair order, pair cap, candidate rule, or success criterion. Freeze and push the correction, update and push the resume checkpoint, pass its gate, then rerun once with the same 120-second command. Retain the first failure in the final report. This is an implementation correction made before any panel outcome was observed. [pcc:unverified]
