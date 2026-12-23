# Amendment 05 — authorized Git checkpoint fallback

Frozen before any F67 outcome. The original protocol left both frozen runs unexecuted after S3 returned HTTP 403.
The owner has now explicitly confirmed that the repository's documented Git checkpoint transport is an authorized
fallback when S3 is unavailable, as independently established in the sibling lane. `[pcc:unverified]`

Accordingly, the execution gate is `CHECKPOINT_TRANSPORT=git scripts/checkpoint.sh push` followed by
`CHECKPOINT_TRANSPORT=git scripts/checkpoint.sh gate`. Both must succeed and their receipt must be retained before
either F67 invocation. Failure of this gate leaves the frozen runs unexecuted. The mathematical construction,
inputs, controls, resource limits and success/kill gates are unchanged.
