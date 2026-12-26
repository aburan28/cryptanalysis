# Post-outcome schoolbook baseline recheck

The all-Karatsuba fixed control aborted during construction under the
frozen 4-GiB cap, before a verdict. It is retained as the candidate
outcome; do not repeat it unchanged or query ordinary targets.

The integration refactored shared source functions while leaving the
schoolbook encoder as the default. On the **same already built test binary**
(SHA-256 `8853162a79d27d85e68db226789234d36e8afee7f57aee400d1a907362723eec`),
run the existing masked two-arm schoolbook fixed-witness test once in a
fresh process with the same 120-second/4-GiB caps. Require its exact
constructed group/S6/signed-row positive and altered-target UNSAT
negative. Record a create-new receipt and streams. This verifies default
path preservation; it cannot rescue the failed candidate or establish
ordinary relation yield. [pcc:unverified]
