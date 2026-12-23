//! Exercise the finned heat sink via the same command scripts as the desktop app.
//! The power checks follow the source strengths and illuminated area in the recipe.
//! Temperature comparisons guard this example against drift. Device qualification requires measurements.

use fieldcraft_engine::{Session, results::Kind};
use serde_json::{Value, json};

const MODEL: &str = concat!(env!("CARGO_MANIFEST_DIR"), "/../../examples/test-dissipateur/test-dissipateur.fc");

fn open_model() -> Session {
    let mut session = Session::default();
    let opened = session.execute("file.open", &json!({"path": MODEL})).unwrap();
    assert_eq!(opened["elements"], 20_316);
    assert_eq!(opened["nodes"], 30_639);
    assert_eq!(opened["results"], json!([]));
    session
}

#[test]
fn test_dissipateur_model_is_ready_without_cached_results() {
    let mut session = open_model();
    let check = session.execute("model.check", &json!({})).unwrap();
    assert_eq!(check["errors"], 0, "{check}");
    assert_eq!(check["warnings"], 0, "{check}");
    assert_eq!(session.model.resolve_set("Flancs-et-fonds").unwrap().faces.len(), 9_100);
}

fn check_noon(reply: &Value, enclosures: usize) -> f64 {
    assert_eq!(reply["dofs"], 30_639);
    let flows = &reply["heat_flows"];
    let loads = flows["loads"].as_array().unwrap();
    let watts = |name: &str| loads.iter().find(|l| l["name"] == name).unwrap()["heat"].as_f64().unwrap();
    let solar = 0.65 * 850.0 * 0.216;
    let input = 6.0 * 60.0 + 12.0 + solar;
    assert!((watts("Soleil-midi") - solar).abs() < 1e-8 * input);
    assert!((watts("Pertes-RF") + watts("Pertes-commande") + solar - input).abs() < 1e-8 * input);
    assert!(flows["imbalance"].as_f64().unwrap().abs() < 1e-8 * input, "{flows}");
    let openings = flows["enclosure_flows"].as_array().unwrap();
    assert_eq!(openings.len(), enclosures);
    assert!(openings.iter().all(|o| o["power_out"].as_f64().unwrap() > 0.0));
    // The modules have no other heat sink. Each interface carries its module's entire input.
    let transfers = flows["transfers"].as_array().unwrap();
    assert_eq!(transfers.len(), 7);
    for link in transfers {
        let expected = if link["name"] == "Air-Commande" { 12.0 } else { 60.0 };
        assert!((link["power_a_to_b"].as_f64().unwrap() - expected).abs() < 1e-8 * expected, "{link}");
    }
    reply["max_temperature"]["value"].as_f64().unwrap()
}

#[test]
#[ignore = "heavy: cargo xtask test --heavy (monthly heavy run)"]
fn test_dissipateur_enclosure_and_daily_cycle() {
    let baseline = open_model().execute("solve.heat", &json!({"step":"Midi","threads":4})).unwrap();
    let original = check_noon(&baseline, 14);
    // Reopen a fresh model, then replay the variant without writing the user's output file.
    let mut session = open_model();
    let mut commands: Vec<Value> = serde_json::from_str(include_str!("../../../examples/test-dissipateur/variante-enceinte.json")).unwrap();
    let open = commands.remove(0);
    assert_eq!(open["command"], "file.open");
    assert_eq!(open["params"]["path"], "examples/test-dissipateur/test-dissipateur.fc");
    assert_eq!(commands.pop().unwrap()["command"], "file.save_as");
    let replies = session.run_script(&Value::Array(commands)).unwrap();
    let solved = |step: &str| replies.iter().find(|r| r["step"] == step && r["heat_flows"].is_object()).unwrap();
    let noon = check_noon(solved("Midi"), 1);
    assert_eq!(session.model.resolve_set("Peau-dissipateur").unwrap().faces.len(), 10_500);
    // Documented reference temperatures in °C, with half a display increment (0.1 °C).
    assert!((original - 115.35).abs() < 0.05, "{original}");
    assert!((noon - 115.82).abs() < 0.05, "{noon}");
    let night = solved("Nuit")["max_temperature"]["value"].as_f64().unwrap();
    let bench = solved("Banc")["max_temperature"]["value"].as_f64().unwrap();
    assert!(bench < night && night < noon, "{bench}, {night}, {noon}");
    let Kind::Heat(cycle) = session.result("Cycle-24h").unwrap().kind() else { panic!("expected thermal history") };
    assert_eq!(cycle.times.len(), 25);
    assert_eq!(cycle.frames.len(), 25);
    assert!(cycle.times.windows(2).all(|t| t[0] < t[1]));
    assert!(cycle.frames.iter().all(|f| f.len() == 30_639 && f.iter().all(|v| v.is_finite())));
    // Hourly snapshots include the initial state. The peak comes after solar noon.
    let peak = |frame: &[f64]| frame.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    assert!(peak(&cycle.frames[15]) > peak(&cycle.frames[12]));
    assert!(peak(&cycle.frames[15]) > peak(&cycle.frames[24]));
    assert_eq!(session.result_steps().filter(|(_, current)| *current).count(), 4);
}
