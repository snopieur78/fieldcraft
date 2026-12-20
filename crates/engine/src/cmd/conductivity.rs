//! Shared conductivity curves. A formula is sampled once, in SI, and the same
//! editable points as a hand-entered table are stored in the model. No expression
//! evaluator is needed to read a model or to solve a step.
use super::{forms, name, req};
use crate::{CommandKind, CommandSpec, EngineError, Result, requirement::Requirement};
use fieldcraft_model::{TemperatureTable, curves::MAX_POINTS};
use serde_json::{Value, json};

pub const CREATE: CommandSpec = CommandSpec {
    id: "model.conductivity_table.create",
    label: "Conductivity Table",
    params: r#"{"name":"Gas","points":[[250,0.02],[350,0.03]]} — 2 to 256 [temperature, conductivity] rows in display units. Linear interpolation with constant endpoints."#,
    form: Some(forms::TABLE_CREATE),
    kind: CommandKind::Model,
    requires: &[],
    run: |s, p| {
        let n = name(p)?;
        s.model.add_conductivity_table(n, req(p, "points")?)?;
        Ok(json!({"name":n}))
    },
};

pub const EDIT: CommandSpec = CommandSpec {
    id: "model.conductivity_table.edit",
    label: "Edit Conductivity Table",
    params: r#"{"name":"Gas","points":[[250,0.02],[350,0.03]]} — replace the points for every coupling using this table."#,
    form: Some(forms::TABLE_EDIT),
    kind: CommandKind::Model,
    requires: &[Requirement::ConductivityTable],
    run: |s, p| {
        let n = name(p)?;
        s.model.replace_conductivity_table(n, req(p, "points")?)?;
        Ok(json!({"name":n}))
    },
};

pub const DELETE: CommandSpec = CommandSpec {
    id: "model.conductivity_table.delete",
    label: "Delete Conductivity Table",
    params: r#"{"name":"Gas"} — remove an unused conductivity table."#,
    form: Some(forms::TABLE_DELETE),
    kind: CommandKind::Model,
    requires: &[Requirement::ConductivityTable],
    run: |s, p| {
        s.model.remove_conductivity_table(name(p)?)?;
        Ok(Value::Null)
    },
};

pub const GENERATE: CommandSpec = CommandSpec {
    id: "model.conductivity_table.generate",
    label: "Generate Conductivity Table",
    params: r#"{"name":"Gas","formula":"0.02 + 1e-4*(T-250)","start":250,"end":350,"count":11} — sample 2 to 256 evenly spaced temperatures in display units. In the expression T is always in K and the result in W/(m K). Operators + - * / ^ and functions exp, ln, sqrt. Creates editable points."#,
    form: Some(forms::TABLE_GENERATE),
    kind: CommandKind::Model,
    requires: &[],
    run: |s, p| {
        let n = name(p)?;
        let points = sample(req(p, "formula")?, req(p, "start")?, req(p, "end")?, req(p, "count")?)?;
        s.model.add_conductivity_table(n, points)?;
        Ok(json!({"name":n}))
    },
};

fn sample(formula: &str, start: f64, end: f64, count: usize) -> Result<TemperatureTable> {
    if !(2..=MAX_POINTS).contains(&count) {
        return Err(EngineError::invalid("count", format!("use 2 to {MAX_POINTS} samples")));
    }
    if !(start >= 0. && start < end && end.is_finite()) {
        return Err(EngineError::invalid("end", "use an increasing interval at or above absolute zero"));
    }
    // Bound the expression work independently of the size of the JSON request.
    if formula.len() > 1024 || !formula.is_ascii() {
        return Err(EngineError::invalid("formula", "use at most 1024 ASCII characters"));
    }
    let mut points = Vec::with_capacity(count);
    let last = count - 1;
    for i in 0..count {
        let t = if i == last { end } else { start + (end - start) * (i as f64 / last as f64) };
        let mut parser = Formula { rest: formula, t };
        let k = parser.expression(0, 0).map_err(|why| EngineError::invalid("formula", format!("{why} at {t} K")))?;
        if !parser.rest.trim().is_empty() {
            return Err(EngineError::invalid("formula", "unexpected text after expression"));
        }
        if k <= 0. {
            return Err(EngineError::invalid("formula", format!("conductivity must be positive at {t} K")));
        }
        points.push([t, k]);
    }
    Ok(TemperatureTable(points))
}

// Precedence climbing (V. Pratt, Top Down Operator Precedence, POPL 1973).
// Each token consumes input. The depth cap also bounds unary and exponent chains.
struct Formula<'a> {
    rest: &'a str,
    t: f64,
}

impl Formula<'_> {
    fn take(&mut self, token: &str) -> bool {
        self.rest = self.rest.trim_start();
        if let Some(tail) = self.rest.strip_prefix(token) {
            self.rest = tail;
            true
        } else {
            false
        }
    }

    fn expression(&mut self, min: u8, depth: usize) -> std::result::Result<f64, &'static str> {
        if depth >= 32 {
            return Err("expression nested too deeply");
        }
        let mut value = if self.take("-") {
            -self.expression(3, depth + 1)?
        } else if self.take("+") {
            self.expression(3, depth + 1)?
        } else if self.take("T") {
            self.t
        } else if let Some(f) = ["sqrt", "exp", "ln", "("].into_iter().find(|f| self.rest.starts_with(f)) {
            if f != "(" {
                self.take(f);
            }
            if !self.take("(") {
                return Err("expected a parenthesized argument");
            }
            let x = self.expression(0, depth + 1)?;
            if !self.take(")") {
                return Err("missing closing parenthesis");
            }
            match f {
                "sqrt" => libm::sqrt(x),
                "exp" => libm::exp(x),
                "ln" => libm::log(x),
                _ => x,
            }
        } else {
            self.number()?
        };
        loop {
            if !value.is_finite() {
                return Err("non-finite result");
            }
            self.rest = self.rest.trim_start();
            let Some(op) = self.rest.chars().next() else { break };
            let precedence = match op {
                '+' | '-' => 1,
                '*' | '/' => 2,
                '^' => 3,
                _ => break,
            };
            if precedence < min {
                break;
            }
            self.rest = self.rest.strip_prefix(op).ok_or("missing operator")?;
            let rhs = self.expression(precedence + u8::from(op != '^'), depth + 1)?;
            value = match op {
                '+' => value + rhs,
                '-' => value - rhs,
                '*' => value * rhs,
                '/' => value / rhs,
                _ => libm::pow(value, rhs),
            };
        }
        Ok(value)
    }

    fn number(&mut self) -> std::result::Result<f64, &'static str> {
        let input = self.rest;
        self.rest = input.trim_start_matches(|c: char| c.is_ascii_digit() || c == '.');
        if self.rest.starts_with(['e', 'E']) {
            self.rest = self.rest.get(1..).ok_or("invalid exponent")?;
            self.rest = self.rest.strip_prefix(['+', '-']).unwrap_or(self.rest).trim_start_matches(|c: char| c.is_ascii_digit());
        }
        input.get(..input.len() - self.rest.len()).and_then(|s| s.parse().ok()).ok_or("expected T, a number, a function or parentheses")
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn formula_generates_editable_si_points_and_rejects_bad_inputs() {
        let table = sample("sqrt(T^2) + 1e-2 * (2^3^2 - 512) + ln(exp(1)) - 1", 250., 350., 3).unwrap();
        assert_eq!(table.0, [[250., 250.], [300., 300.], [350., 350.]]);
        assert_eq!(sample("10 - -2^2", 0., 1., 2).unwrap().0[0][1], 14.);
        for bad in ["", "T/0", "T-300", "sqrt(-1)", "exp(1e99)", "1e+", "T garbage", "T(", "1+(", "NaN", "λ", "ln T", "sqrtT", "sqrt3", "1e999"] {
            assert!(sample(bad, 250., 350., 3).is_err(), "{bad}");
        }
        assert!(sample(&format!("{}T", "-".repeat(500)), 250., 350., 3).is_err());
        assert!(sample("T", 250., 350., usize::MAX).is_err());
        assert!(sample("T", 250., 200., 3).is_err());
    }
}
