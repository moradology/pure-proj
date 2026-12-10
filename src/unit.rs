//! [`LinearUnit`]: a validated projected-CRS linear unit (metres per coordinate unit).

/// Metres per projected coordinate unit: always finite and strictly positive.
#[derive(Debug, Clone, Copy, PartialEq, PartialOrd)]
pub struct LinearUnit(f64);

impl LinearUnit {
    /// The metre.
    pub const METRE: Self = Self(1.0);
    /// The international foot (`0.3048 m`).
    pub const FOOT: Self = Self(0.3048);
    /// The US survey foot (`1200 / 3937 m`).
    pub const US_SURVEY_FOOT: Self = Self(1200.0 / 3937.0);

    /// A unit of `metres_per_unit` metres; `None` unless finite and strictly positive.
    #[inline]
    pub fn new(metres_per_unit: f64) -> Option<Self> {
        (metres_per_unit.is_finite() && metres_per_unit > 0.0).then_some(Self(metres_per_unit))
    }

    /// Metres per coordinate unit.
    #[inline]
    pub const fn metres(self) -> f64 {
        self.0
    }

    /// Parse a CF/PROJ/WKT linear unit name (case-, underscore-, and hyphen-insensitive), such
    /// as `"metre"`, `"km"`, `"US survey foot"`. Returns `None` for unknown or angular units.
    pub fn from_name(raw: &str) -> Option<Self> {
        let mut buf = [0u8; 32];
        let mut len = 0usize;
        let mut prev_space = true;
        for ch in raw.chars() {
            if ch.is_whitespace() || ch == '_' || ch == '-' {
                if !prev_space {
                    if len >= buf.len() {
                        return None;
                    }
                    buf[len] = b' ';
                    len += 1;
                    prev_space = true;
                }
            } else if ch.is_ascii() {
                if len >= buf.len() {
                    return None;
                }
                buf[len] = (ch as u8).to_ascii_lowercase();
                len += 1;
                prev_space = false;
            } else {
                return None;
            }
        }
        if len > 0 && buf[len - 1] == b' ' {
            len -= 1;
        }
        let norm = std::str::from_utf8(&buf[..len]).ok()?;
        let m = match norm {
            "m" | "meter" | "meters" | "metre" | "metres" => 1.0,
            "km" | "kilometer" | "kilometers" | "kilometre" | "kilometres" => 1000.0,
            "cm" | "centimeter" | "centimeters" | "centimetre" | "centimetres" => 0.01,
            "mm" | "millimeter" | "millimeters" | "millimetre" | "millimetres" => 0.001,
            "dm" | "decimeter" | "decimeters" | "decimetre" | "decimetres" => 0.1,
            "ft" | "foot" | "feet" | "international foot" | "international feet"
            | "foot international" => 0.3048,
            "ftus" | "us survey foot" | "us survey feet" | "survey foot" | "survey feet"
            | "foot us" | "us foot" | "us feet" | "us ft" | "ft us" => 1200.0 / 3937.0,
            "mi" | "mile" | "miles" | "statute mile" | "international mile" => 1609.344,
            "yd" | "yard" | "yards" | "international yard" => 0.9144,
            _ => return None,
        };
        Some(Self(m))
    }
}

impl Default for LinearUnit {
    fn default() -> Self {
        Self::METRE
    }
}

impl TryFrom<f64> for LinearUnit {
    type Error = crate::CrsError;

    fn try_from(metres_per_unit: f64) -> Result<Self, Self::Error> {
        Self::new(metres_per_unit).ok_or(crate::CrsError::InvalidUnit)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn rejects_non_positive_and_non_finite() {
        for bad in [0.0, -0.0, -1.0, f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
            assert!(LinearUnit::new(bad).is_none(), "{bad}");
            assert!(LinearUnit::try_from(bad).is_err(), "{bad}");
        }
        assert_eq!(LinearUnit::new(0.3048), Some(LinearUnit::FOOT));
    }

    #[test]
    fn parses_names() {
        assert_eq!(
            LinearUnit::from_name(" US_Survey-Foot "),
            Some(LinearUnit::US_SURVEY_FOOT)
        );
        assert_eq!(
            LinearUnit::from_name("kilometre").map(LinearUnit::metres),
            Some(1000.0)
        );
        assert_eq!(LinearUnit::from_name("degree"), None);
    }
}
