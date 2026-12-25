//! Deterministic evidence scoring for research leads.
//!
//! Scores rank experiment priority only. They are not security or truth
//! claims, and no priority calculation can override an integrity failure.

use std::cmp::Ordering;

/// The evidence events that contribute to a lead's score.
#[derive(Clone, Copy, Debug, Eq, Hash, Ord, PartialEq, PartialOrd)]
#[repr(usize)]
pub enum EvidenceEvent {
    Identity = 0,
    PlantedControl = 1,
    NaturalRelations = 2,
    CommonRank = 3,
    ComponentAdvantage = 4,
    EndToEndAdvantage = 5,
    Scaling = 6,
    IndependentReplay = 7,
    LeanProof = 8,
}

impl EvidenceEvent {
    const COUNT: usize = 9;

    const fn points(self) -> u32 {
        match self {
            Self::Identity | Self::PlantedControl | Self::IndependentReplay | Self::LeanProof => 5,
            Self::NaturalRelations | Self::CommonRank => 10,
            Self::ComponentAdvantage | Self::Scaling => 15,
            Self::EndToEndAdvantage => 20,
        }
    }

    const fn prerequisite(self) -> Option<Self> {
        match self {
            Self::CommonRank => Some(Self::NaturalRelations),
            Self::ComponentAdvantage => Some(Self::CommonRank),
            Self::EndToEndAdvantage => Some(Self::ComponentAdvantage),
            Self::Scaling => Some(Self::EndToEndAdvantage),
            _ => None,
        }
    }
}

/// The outcome of an evidence event.
///
/// Censored and timed-out events must be recorded as `Inconclusive`: they add
/// no points, but are not negative evidence and do not remove existing points.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum EvidenceStatus {
    Supported,
    Inconclusive,
}

/// Evidence and experiment-log gates used to score one lead.
///
/// Each `(event, status)` pair is an observation. Repeated observations are
/// allowed, but each event contributes at most once. The boolean fields are
/// explicit log fields; the scorer does not infer them from prose or events.
#[derive(Clone, Debug)]
pub struct LeadEvidence {
    pub lead_id: String,
    pub events: Vec<(EvidenceEvent, EvidenceStatus)>,
    pub integrity_failed: bool,
    pub natural_arbitrary_targets: bool,
    pub full_cost_boundary: bool,
    pub independent_replay: bool,
    pub matched_direct_pdp_baseline: bool,
    pub best_ic_and_same_target_rho_baselines: bool,
    /// Frozen expected-information value, in the inclusive range 1–10.
    pub information_value: u8,
    /// Estimated cost of the smallest discriminating experiment.
    pub cpu_hours: f64,
}

/// The capped score and experiment priority for a lead.
#[derive(Clone, Debug)]
pub struct LeadScore {
    pub lead_id: String,
    pub score: u32,
    pub priority: f64,
    pub integrity_failed: bool,
    pub cpu_hours: f64,
}

impl LeadScore {
    /// Whether this lead passed the integrity hard gate.
    ///
    /// A zero score still has zero priority and is not eligible for promotion.
    pub fn integrity_valid(&self) -> bool {
        !self.integrity_failed
    }
}

/// Score a lead according to the frozen lead-scoring rules.
///
/// Unsupported prerequisites suppress only the child event. Integrity failure
/// suppresses the entire score and priority. Otherwise all applicable hard
/// caps are applied by taking their minimum.
pub fn score_lead(evidence: &LeadEvidence) -> LeadScore {
    if evidence.integrity_failed {
        return LeadScore {
            lead_id: evidence.lead_id.clone(),
            score: 0,
            priority: 0.0,
            integrity_failed: true,
            cpu_hours: evidence.cpu_hours,
        };
    }

    let mut supported = [false; EvidenceEvent::COUNT];
    for &(event, status) in &evidence.events {
        if status == EvidenceStatus::Supported {
            supported[event as usize] = true;
        }
    }

    let mut raw_score = 0;
    let mut awarded = [false; EvidenceEvent::COUNT];
    for event in [
        EvidenceEvent::Identity,
        EvidenceEvent::PlantedControl,
        EvidenceEvent::NaturalRelations,
        EvidenceEvent::CommonRank,
        EvidenceEvent::ComponentAdvantage,
        EvidenceEvent::EndToEndAdvantage,
        EvidenceEvent::Scaling,
        EvidenceEvent::IndependentReplay,
        EvidenceEvent::LeanProof,
    ] {
        let prerequisite_met = event
            .prerequisite()
            .is_none_or(|parent| awarded[parent as usize]);
        if supported[event as usize] && prerequisite_met {
            awarded[event as usize] = true;
            raw_score += event.points();
        }
    }

    let mut cap = 100;
    if !evidence.natural_arbitrary_targets {
        cap = cap.min(39);
    }
    if !evidence.full_cost_boundary {
        cap = cap.min(49);
    }
    if !evidence.independent_replay {
        cap = cap.min(24);
    }
    if !evidence.matched_direct_pdp_baseline {
        cap = cap.min(39);
    }
    if !evidence.best_ic_and_same_target_rho_baselines {
        cap = cap.min(59);
    }

    let score = raw_score.min(cap);
    let denominator = evidence.cpu_hours.max(0.1);
    let priority = f64::from(score) * f64::from(evidence.information_value) / denominator;

    LeadScore {
        lead_id: evidence.lead_id.clone(),
        score,
        priority,
        integrity_failed: false,
        cpu_hours: evidence.cpu_hours,
    }
}

/// Compare scores in deterministic priority order.
///
/// Integrity-valid leads come first, followed by descending priority,
/// descending score, ascending CPU hours, and finally lexical lead id.
pub fn compare_lead_scores(left: &LeadScore, right: &LeadScore) -> Ordering {
    left.integrity_failed
        .cmp(&right.integrity_failed)
        .then_with(|| right.priority.total_cmp(&left.priority))
        .then_with(|| right.score.cmp(&left.score))
        .then_with(|| left.cpu_hours.total_cmp(&right.cpu_hours))
        .then_with(|| left.lead_id.cmp(&right.lead_id))
}

/// Score and deterministically order leads from highest to lowest priority.
pub fn rank_leads(evidence: &[LeadEvidence]) -> Vec<LeadScore> {
    let mut scores: Vec<_> = evidence.iter().map(score_lead).collect();
    scores.sort_by(compare_lead_scores);
    scores
}

#[cfg(test)]
mod tests {
    use super::*;

    fn complete_evidence(lead_id: &str) -> LeadEvidence {
        LeadEvidence {
            lead_id: lead_id.to_owned(),
            events: vec![
                (EvidenceEvent::Identity, EvidenceStatus::Supported),
                (EvidenceEvent::PlantedControl, EvidenceStatus::Supported),
                (EvidenceEvent::NaturalRelations, EvidenceStatus::Supported),
                (EvidenceEvent::CommonRank, EvidenceStatus::Supported),
                (EvidenceEvent::ComponentAdvantage, EvidenceStatus::Supported),
                (EvidenceEvent::EndToEndAdvantage, EvidenceStatus::Supported),
                (EvidenceEvent::Scaling, EvidenceStatus::Supported),
                (EvidenceEvent::IndependentReplay, EvidenceStatus::Supported),
                (EvidenceEvent::LeanProof, EvidenceStatus::Supported),
            ],
            integrity_failed: false,
            natural_arbitrary_targets: true,
            full_cost_boundary: true,
            independent_replay: true,
            matched_direct_pdp_baseline: true,
            best_ic_and_same_target_rho_baselines: true,
            information_value: 10,
            cpu_hours: 2.0,
        }
    }

    #[test]
    fn duplicate_events_add_no_points() {
        let mut evidence = complete_evidence("duplicates");
        evidence.events = vec![
            (EvidenceEvent::Identity, EvidenceStatus::Supported),
            (EvidenceEvent::Identity, EvidenceStatus::Supported),
            (EvidenceEvent::Identity, EvidenceStatus::Inconclusive),
            (EvidenceEvent::PlantedControl, EvidenceStatus::Inconclusive),
            (EvidenceEvent::PlantedControl, EvidenceStatus::Inconclusive),
        ];

        assert_eq!(score_lead(&evidence).score, 5);
    }

    #[test]
    fn children_do_not_award_or_satisfy_missing_parents() {
        let mut evidence = complete_evidence("prerequisites");
        evidence.events = vec![
            (EvidenceEvent::CommonRank, EvidenceStatus::Supported),
            (EvidenceEvent::ComponentAdvantage, EvidenceStatus::Supported),
            (EvidenceEvent::EndToEndAdvantage, EvidenceStatus::Supported),
            (EvidenceEvent::Scaling, EvidenceStatus::Supported),
        ];
        assert_eq!(score_lead(&evidence).score, 0);

        evidence.events = vec![
            (EvidenceEvent::NaturalRelations, EvidenceStatus::Supported),
            (EvidenceEvent::CommonRank, EvidenceStatus::Supported),
            (EvidenceEvent::ComponentAdvantage, EvidenceStatus::Supported),
            (EvidenceEvent::EndToEndAdvantage, EvidenceStatus::Supported),
            (EvidenceEvent::Scaling, EvidenceStatus::Supported),
        ];
        assert_eq!(score_lead(&evidence).score, 70);
    }

    #[test]
    fn every_hard_cap_is_applied() {
        let cases: [(u32, fn(&mut LeadEvidence)); 5] = [
            (39, |e: &mut LeadEvidence| {
                e.natural_arbitrary_targets = false
            }),
            (49, |e: &mut LeadEvidence| e.full_cost_boundary = false),
            (24, |e: &mut LeadEvidence| e.independent_replay = false),
            (39, |e: &mut LeadEvidence| {
                e.matched_direct_pdp_baseline = false
            }),
            (59, |e: &mut LeadEvidence| {
                e.best_ic_and_same_target_rho_baselines = false
            }),
        ];

        for (expected, disable_gate) in cases {
            let mut evidence = complete_evidence("cap");
            disable_gate(&mut evidence);
            assert_eq!(score_lead(&evidence).score, expected);
        }

        let mut evidence = complete_evidence("combined-caps");
        evidence.full_cost_boundary = false;
        evidence.independent_replay = false;
        assert_eq!(score_lead(&evidence).score, 24);
    }

    #[test]
    fn integrity_failure_receives_no_score_or_priority() {
        let mut evidence = complete_evidence("invalid");
        evidence.integrity_failed = true;

        let score = score_lead(&evidence);
        assert_eq!(score.score, 0);
        assert_eq!(score.priority, 0.0);
        assert!(!score.integrity_valid());
    }

    #[test]
    fn censored_events_are_inconclusive_not_success_or_negative() {
        let mut evidence = complete_evidence("censored");
        evidence.events = vec![
            (EvidenceEvent::Identity, EvidenceStatus::Supported),
            (EvidenceEvent::PlantedControl, EvidenceStatus::Inconclusive),
            (EvidenceEvent::LeanProof, EvidenceStatus::Inconclusive),
        ];

        let score = score_lead(&evidence);
        assert_eq!(score.score, 5);
        assert_eq!(score.priority, 25.0);
    }

    #[test]
    fn priority_uses_information_per_cost_with_cost_floor() {
        let mut evidence = complete_evidence("cheap");
        evidence.events = vec![(EvidenceEvent::Identity, EvidenceStatus::Supported)];
        evidence.information_value = 4;
        evidence.cpu_hours = 0.01;
        assert_eq!(score_lead(&evidence).priority, 200.0);

        evidence.cpu_hours = 2.0;
        assert_eq!(score_lead(&evidence).priority, 10.0);
    }

    #[test]
    fn ordering_is_deterministic_and_uses_every_tiebreaker() {
        let mut high = complete_evidence("high");
        high.events = vec![(EvidenceEvent::Identity, EvidenceStatus::Supported)];
        high.information_value = 8;
        high.cpu_hours = 1.0;

        let mut low = high.clone();
        low.lead_id = "low".to_owned();
        low.information_value = 2;

        let mut cheap = high.clone();
        cheap.lead_id = "cheap".to_owned();
        cheap.information_value = 4;
        cheap.cpu_hours = 1.0;

        let mut tie_b = cheap.clone();
        tie_b.lead_id = "tie-b".to_owned();
        tie_b.information_value = 2;
        tie_b.cpu_hours = 0.5;
        let mut tie_a = tie_b.clone();
        tie_a.lead_id = "tie-a".to_owned();

        let mut invalid = complete_evidence("invalid");
        invalid.integrity_failed = true;

        let ranked = rank_leads(&[
            invalid.clone(),
            tie_b.clone(),
            low.clone(),
            high.clone(),
            cheap.clone(),
            tie_a.clone(),
        ]);
        let ids: Vec<_> = ranked.iter().map(|score| score.lead_id.as_str()).collect();
        assert_eq!(ids, ["high", "tie-a", "tie-b", "cheap", "low", "invalid"]);

        let reranked = rank_leads(&[tie_a, high, invalid, cheap, tie_b, low]);
        let reranked_ids: Vec<_> = reranked
            .iter()
            .map(|score| score.lead_id.as_str())
            .collect();
        assert_eq!(reranked_ids, ids);
    }

    #[test]
    fn zero_score_has_zero_priority_but_remains_a_cheap_falsifier() {
        let mut evidence = complete_evidence("falsifier");
        evidence.events.clear();
        evidence.information_value = 10;
        evidence.cpu_hours = 0.1;

        let score = score_lead(&evidence);
        assert_eq!(score.score, 0);
        assert_eq!(score.priority, 0.0);
        assert!(score.integrity_valid());
    }
}
