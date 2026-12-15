//! Rebuild the entire rational table from the mixed basis. Only the older
//! divisor primitive and second pullback are used for construction.
use super::divisor_a::{cantor, gamma, neg, pull1, pull2, push, scalar, Div};
use super::elliptic_a::{add_base as plus, mul_base as times, points, EP};
use serde_json::{json, Value};
use std::collections::BTreeMap;

#[test]
fn cm19_mixed_product() {
    let data: Value = serde_json::from_str(include_str!(
        "../../../research/cm19_complement_20261215/qualification/cli.stdout"
    ))
    .unwrap();
    assert_eq!(
        data["columns"],
        json!(["P", "Q", "u", "v", "p1", "p2", "H3", "K", "roots"])
    );
    let mut archived = BTreeMap::new();
    for row in data["classes"].as_array().unwrap() {
        let div = Div {
            u: serde_json::from_value(row[2].clone()).unwrap(),
            v: serde_json::from_value(row[3].clone()).unwrap(),
        };
        assert!(archived.insert(div, row).is_none());
    }
    let all = points();
    assert_eq!(all.len(), 11);
    let mut tab = BTreeMap::new();
    let mut swapped = 0;
    for &p in &all {
        for &q in &all {
            let a = cantor(&gamma(p), &pull2(q));
            let row = archived.remove(&a).expect("unique archived class");
            let r = plus(times(p, 9), times(q, 2));
            let h = plus(times(p, 3), times(q, 3));
            assert_eq!(
                &row.as_array().unwrap()[4..8],
                &[json!(p), json!(r), json!(h), json!(q)]
            );
            let input: EP = serde_json::from_value(row[0].clone()).unwrap();
            let other: EP = serde_json::from_value(row[1].clone()).unwrap();
            assert_eq!((p, q), (plus(input, times(other, 8)), times(other, 3)));
            let packet = push(&a);
            assert_eq!(packet.pair, (p, r));
            assert_eq!(packet.kind, row[8].as_str().unwrap());
            assert!(packet.roots.iter().all(|x| packet.field.pow(*x, 49) == *x));
            assert_eq!(cantor(&pull1(p), &pull2(r)), scalar(&a, 2));
            if p != q {
                assert_ne!(cantor(&gamma(q), &pull2(p)), a);
                swapped += 1;
            }
            assert!(tab.insert((p, q), a).is_none());
        }
    }
    assert!(archived.is_empty());
    assert_eq!((tab.len(), swapped), (121, 110));
    let mut additions = 0;
    for (&(p, q), a) in &tab {
        assert_eq!(neg(a), tab[&(times(p, 10), times(q, 10))]);
        for (&(r, s), b) in &tab {
            assert_eq!(cantor(a, b), tab[&(plus(p, r), plus(q, s))]);
            additions += 1;
        }
    }
    assert_eq!(additions, 14641);
    println!(
        "{} classes, {swapped} swap rejections, {additions} ordered additions",
        tab.len()
    );
}
