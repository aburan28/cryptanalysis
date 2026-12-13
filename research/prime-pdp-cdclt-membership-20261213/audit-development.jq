def median:
  sort as $s
  | ($s | length) as $n
  | if ($n % 2) == 1
    then $s[($n / 2 | floor)]
    else (($s[$n / 2 - 1] + $s[$n / 2]) / 2)
    end;

def schedule_rank:
  if . == "01-2" then 0
  elif . == "02-1" then 1
  elif . == "12-0" then 2
  else 3
  end;

[.[].rows[]] as $rows
| [$rows
   | group_by([.schedule, .class, .B])[]
   | {
       schedule: .[0].schedule,
       class: .[0].class,
       B: .[0].B,
       fp: ([.[].charged_fp_ops] | median),
       decisions: ([.[].decisions] | median),
       direct: ([.[].direct_charged_fp_ops] | median)
     }] as $medians
| [$medians
   | group_by([.schedule, .class])[]
   | . as $group
   | ([range(0; $group | length) as $i
       | range($i + 1; $group | length) as $j
       | ((($group[$j].fp | log) - ($group[$i].fp | log))
          / (($group[$j].B | log) - ($group[$i].B | log)))] | median) as $fp_slope
   | ([range(0; $group | length) as $i
       | range($i + 1; $group | length) as $j
       | ((($group[$j].decisions | log) - ($group[$i].decisions | log))
          / (($group[$j].B | log) - ($group[$i].B | log)))] | median) as $decision_slope
   | {
       schedule: $group[0].schedule,
       class: $group[0].class,
       fp_slope: $fp_slope,
       decision_slope: $decision_slope
     }] as $slopes
| [$rows
   | group_by(.schedule)[]
   | . as $group
   | ($group[0].schedule) as $schedule
   | ($slopes | map(select(.schedule == $schedule))) as $schedule_slopes
   | {
       schedule: $schedule,
       correct: ($group | all(.verified)),
       max_fp_slope: ($schedule_slopes | map(.fp_slope) | max),
       max_decision_slope: ($schedule_slopes | map(.decision_slope) | max),
       median_ratio_to_direct: ([$group[] | .charged_fp_ops / .direct_charged_fp_ops] | median),
       decisions: ($group | map(.decisions) | add),
       tie_rank: ($schedule | schedule_rank)
     }
   ]
| sort_by([if .correct then 0 else 1 end, .max_fp_slope,
           .median_ratio_to_direct, .decisions, .tie_rank]) as $scores
| ($scores[0].schedule) as $winner
| [$medians[]
   | select(.schedule == $winner and (.B == 96 or .B == 192))
   | {
       B,
       class,
       candidate: .fp,
       direct,
       ratio: (.fp / .direct),
       candidate_lt_direct: (.fp < .direct)
     }] as $high_B
| {
    schema: "membership-cdclt-independent-audit/v1",
    study_id: "prime-pdp-cdclt-membership-20261213",
    method: "jq recomputation from raw rung rows; no summary input",
    integrity: {
      rows: ($rows | length),
      verified: ($rows | all(.verified)),
      bad_outcomes: ([$rows[]
        | select((.class == "planted" and .outcome != "SAT")
                 or (.class == "exact-unsat" and .outcome != "UNSAT"))] | length),
      unique_ir: ($rows | map(.ir_sha256) | unique | length)
    },
    slopes: $slopes,
    scores: ($scores | map(del(.tie_rank))),
    winner: $winner,
    high_B: $high_B,
    verdict: (if (($rows | all(.verified))
                  and $scores[0].max_fp_slope < 1.90
                  and $scores[0].max_decision_slope < 1.90
                  and ($high_B | all(.candidate_lt_direct)))
              then "PASS"
              else "KILL_MEMBERSHIP_CDCLT"
              end),
    evidence: "[pcc:unverified]"
  }
