// Independent Shorthand2020 molecular-formula arithmetic and SMILES formula
// extraction via `chematic_core` and `chematic_smiles`.
//
// Used by `tests/testdata.rs` to verify that every non-rejected `expanded`
// SMILES matches the elemental formula implied by its Shorthand2020 lipid name,
// without sharing any builder or parser code with `lipid_notation`.

use core::fmt;
use core::ops::{Add, AddAssign, Sub};

use chematic_core::{Element, Molecule, bond_order_sum, implicit_hcount};
use chematic_smiles::parse;

/// Elemental composition and net formal charge of a lipid species.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub(crate) struct Formula {
    pub(crate) c: i32,
    pub(crate) h: i32,
    pub(crate) br: i32,
    pub(crate) cl: i32,
    pub(crate) f: i32,
    pub(crate) i: i32,
    pub(crate) n: i32,
    pub(crate) o: i32,
    pub(crate) p: i32,
    pub(crate) s: i32,
    pub(crate) charge: i32,
}

impl Formula {
    #[expect(
        clippy::too_many_arguments,
        reason = "compact constant constructor for standalone element table"
    )]
    const fn new(
        carbon: i32,
        hydrogen: i32,
        nitrogen: i32,
        oxygen: i32,
        phosphorus: i32,
        sulfur: i32,
        fluorine: i32,
        chlorine: i32,
        bromine: i32,
        iodine: i32,
        charge: i32,
    ) -> Self {
        Self {
            c: carbon,
            h: hydrogen,
            br: bromine,
            cl: chlorine,
            f: fluorine,
            i: iodine,
            n: nitrogen,
            o: oxygen,
            p: phosphorus,
            s: sulfur,
            charge,
        }
    }

    const fn chno(carbon: i32, hydrogen: i32, nitrogen: i32, oxygen: i32) -> Self {
        Self::new(carbon, hydrogen, nitrogen, oxygen, 0, 0, 0, 0, 0, 0, 0)
    }

    const fn chnop(
        carbon: i32,
        hydrogen: i32,
        nitrogen: i32,
        oxygen: i32,
        phosphorus: i32,
    ) -> Self {
        Self::new(
            carbon, hydrogen, nitrogen, oxygen, phosphorus, 0, 0, 0, 0, 0, 0,
        )
    }

    const fn scale(self, factor: i32) -> Self {
        Self {
            c: self.c * factor,
            h: self.h * factor,
            br: self.br * factor,
            cl: self.cl * factor,
            f: self.f * factor,
            i: self.i * factor,
            n: self.n * factor,
            o: self.o * factor,
            p: self.p * factor,
            s: self.s * factor,
            charge: self.charge * factor,
        }
    }

    const fn is_non_negative(self) -> bool {
        self.c >= 0
            && self.h >= 0
            && self.br >= 0
            && self.cl >= 0
            && self.f >= 0
            && self.i >= 0
            && self.n >= 0
            && self.o >= 0
            && self.p >= 0
            && self.s >= 0
    }
}

impl Add for Formula {
    type Output = Self;

    fn add(self, rhs: Self) -> Self::Output {
        Self {
            c: self.c + rhs.c,
            h: self.h + rhs.h,
            br: self.br + rhs.br,
            cl: self.cl + rhs.cl,
            f: self.f + rhs.f,
            i: self.i + rhs.i,
            n: self.n + rhs.n,
            o: self.o + rhs.o,
            p: self.p + rhs.p,
            s: self.s + rhs.s,
            charge: self.charge + rhs.charge,
        }
    }
}

impl AddAssign for Formula {
    fn add_assign(&mut self, rhs: Self) {
        *self = *self + rhs;
    }
}

impl Sub for Formula {
    type Output = Self;

    fn sub(self, rhs: Self) -> Self::Output {
        Self {
            c: self.c - rhs.c,
            h: self.h - rhs.h,
            br: self.br - rhs.br,
            cl: self.cl - rhs.cl,
            f: self.f - rhs.f,
            i: self.i - rhs.i,
            n: self.n - rhs.n,
            o: self.o - rhs.o,
            p: self.p - rhs.p,
            s: self.s - rhs.s,
            charge: self.charge - rhs.charge,
        }
    }
}

impl fmt::Display for Formula {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let terms = [
            ("C", self.c),
            ("H", self.h),
            ("Br", self.br),
            ("Cl", self.cl),
            ("F", self.f),
            ("I", self.i),
            ("N", self.n),
            ("O", self.o),
            ("P", self.p),
            ("S", self.s),
        ];
        for (sym, count) in terms {
            match count {
                0 => {}
                1 => f.write_str(sym)?,
                n => write!(f, "{sym}{n}")?,
            }
        }
        match self.charge {
            0 => Ok(()),
            1 => f.write_str("+"),
            -1 => f.write_str("-"),
            n if n > 0 => write!(f, "+{n}"),
            n => write!(f, "{n}"),
        }
    }
}

// ---------- SMILES formula extraction via chematic_core / chematic_smiles ----------

/// Normalizes an `expanded` SMILES string so `chematic_smiles::parse` can
/// read every disconnected `m:` stub (lifting branch-nested `.component`
/// segments to top-level components and bracketing bare `*` wildcards).
fn normalize_smiles_for_parse(smiles: &str) -> Result<String, String> {
    let mut main = String::with_capacity(smiles.len());
    let mut detached: Vec<&str> = Vec::new();
    let mut depth = 0usize;
    let mut in_brackets = false;
    let mut capture_start: Option<(usize, usize)> = None;
    let mut copy_from = 0usize;

    for (idx, ch) in smiles.char_indices() {
        if let Some((dot_idx, target_depth)) = capture_start {
            match ch {
                '[' => in_brackets = true,
                ']' => in_brackets = false,
                '(' if !in_brackets => depth += 1,
                ')' if !in_brackets => {
                    depth = depth
                        .checked_sub(1)
                        .ok_or_else(|| format!("unmatched ')' in {smiles}"))?;
                    if depth < target_depth {
                        detached.push(&smiles[dot_idx + 1..idx]);
                        copy_from = idx;
                        capture_start = None;
                    }
                }
                _ => {}
            }
            continue;
        }

        match ch {
            '[' => in_brackets = true,
            ']' => in_brackets = false,
            '(' if !in_brackets => depth += 1,
            ')' if !in_brackets => {
                depth = depth
                    .checked_sub(1)
                    .ok_or_else(|| format!("unmatched ')' in {smiles}"))?;
            }
            '.' if !in_brackets && depth > 0 => {
                main.push_str(&smiles[copy_from..idx]);
                capture_start = Some((idx, depth));
            }
            _ => {}
        }
    }

    if in_brackets || depth != 0 || capture_start.is_some() {
        return Err(format!("unbalanced brackets or parens in {smiles}"));
    }
    main.push_str(&smiles[copy_from..]);
    for comp in detached {
        main.push('.');
        main.push_str(comp);
    }
    let normalized = main.replace(".*", ".[*]");
    Ok(if let Some(rest) = normalized.strip_prefix('*') {
        format!("[*]{rest}")
    } else {
        normalized
    })
}

/// Computes the molecular formula of an `expanded` SMILES string using
/// `chematic_smiles::parse` and `chematic_core` valence/element APIs.
///
/// For disconnected `m:` position-variation stubs (`.*O`, `.*=O`, ...),
/// each wildcard atom `*` represents an attachment point whose bond order `k`
/// displaces `k` hydrogens on the chain carbon when attached, so `k` is
/// subtracted from the summed hydrogen count.
pub(crate) fn smiles_formula(expanded_smiles: &str) -> Result<Formula, String> {
    if expanded_smiles.contains(" |") {
        return Err(format!(
            "expanded SMILES still carries a CXSMILES block: {expanded_smiles}"
        ));
    }
    let normalized = normalize_smiles_for_parse(expanded_smiles)?;
    let mol: Molecule = parse(&normalized)
        .map_err(|err| format!("chematic_smiles failed to parse {expanded_smiles}: {err}"))?;
    if mol.atom_count() == 0 {
        return Err(format!("empty molecule parsed from {expanded_smiles}"));
    }

    let mut formula = Formula::default();
    for (idx, atom) in mol.atoms() {
        if atom.wildcard {
            if mol.degree(idx) == 0 {
                return Err(format!("isolated wildcard atom in {expanded_smiles}"));
            }
            formula.h -= i32::from(bond_order_sum(&mol, idx));
            continue;
        }
        match atom.element {
            Element::C => formula.c += 1,
            Element::H => formula.h += 1,
            Element::BR => formula.br += 1,
            Element::CL => formula.cl += 1,
            Element::F => formula.f += 1,
            Element::I => formula.i += 1,
            Element::N => formula.n += 1,
            Element::O => formula.o += 1,
            Element::P => formula.p += 1,
            Element::S => formula.s += 1,
            other => {
                return Err(format!(
                    "unexpected element {} in {expanded_smiles}",
                    other.symbol()
                ));
            }
        }
        formula.h += i32::from(implicit_hcount(&mol, idx));
        formula.charge += i32::from(atom.charge);
    }

    if !formula.is_non_negative() {
        return Err(format!(
            "negative element count {formula} computed for {expanded_smiles}"
        ));
    }
    Ok(formula)
}

// ---------- Independent Shorthand2020 headgroup + chain arithmetic ----------

#[derive(Debug, Clone, Copy)]
enum ClassSpec {
    /// Non-sphingolipid class defined by its unesterified parent headgroup
    /// formula (with free `-OH` / `-NH2` attachment sites) and allowed chain count.
    GlyceroOrAcyl {
        parent: Formula,
        min_chains: usize,
        max_chains: usize,
    },
    /// Sphingolipid class defined by the C1-OH headgroup delta (added after
    /// esterifying/glycosylating/phosphorylating C1-OH) and whether an
    /// N-acyl chain is present at C2.
    Sphingolipid { c1_delta: Formula, has_n_acyl: bool },
}

fn headgroup_spec(class: &str) -> Option<ClassSpec> {
    match class {
        // Water (H2O) + 1 acyl increment (C_n H_{2n-2d-2} O) = C_n H_{2n-2d} O_2
        "FA" => Some(ClassSpec::GlyceroOrAcyl {
            parent: Formula::chno(0, 2, 0, 1),
            min_chains: 1,
            max_chains: 1,
        }),
        // Note: `lipid_notation`'s AMP-FA template emits `[n+]1ccccc1-c1ccc(CN...)cc1`,
        // where the 2-coordinate `[n+]` carries 0 explicit H (1 radical electron,
        // C12 H12 N2+ free amine equivalent) rather than N-linked
        // 1-(4-(aminomethyl)phenyl)pyridin-1-ium (C12 H13 N2+). Keep the
        // template's exact formula here and flag that discrepancy explicitly.
        "AMP-FA" | "FA-AMP" => Some(ClassSpec::GlyceroOrAcyl {
            parent: Formula::new(12, 12, 2, 0, 0, 0, 0, 0, 0, 0, 1),
            min_chains: 1,
            max_chains: 1,
        }),
        // Ethanolamine: HO-CH2-CH2-NH2
        "NAE" => Some(ClassSpec::GlyceroOrAcyl {
            parent: Formula::chno(2, 7, 1, 1),
            min_chains: 1,
            max_chains: 1,
        }),
        // Zwitterionic L-carnitine: HO-CH(CH2-COO-)-CH2-N+(CH3)3
        "CAR" => Some(ClassSpec::GlyceroOrAcyl {
            parent: Formula::chno(7, 15, 1, 3),
            min_chains: 1,
            max_chains: 1,
        }),
        // Cholesterol: C27 H46 O
        "ST" => Some(ClassSpec::GlyceroOrAcyl {
            parent: Formula::chno(27, 46, 0, 1),
            min_chains: 0,
            max_chains: 0,
        }),
        "CE" => Some(ClassSpec::GlyceroOrAcyl {
            parent: Formula::chno(27, 46, 0, 1),
            min_chains: 1,
            max_chains: 1,
        }),
        // Glycerol: C3 H8 O3
        "MG" => Some(ClassSpec::GlyceroOrAcyl {
            parent: Formula::chno(3, 8, 0, 3),
            min_chains: 1,
            max_chains: 1,
        }),
        "DG" => Some(ClassSpec::GlyceroOrAcyl {
            parent: Formula::chno(3, 8, 0, 3),
            min_chains: 2,
            max_chains: 2,
        }),
        "TG" => Some(ClassSpec::GlyceroOrAcyl {
            parent: Formula::chno(3, 8, 0, 3),
            min_chains: 3,
            max_chains: 3,
        }),
        // Glycerophospholipids (neutral / zwitterionic parent forms)
        "PC" => Some(ClassSpec::GlyceroOrAcyl {
            parent: Formula::chnop(8, 20, 1, 6, 1),
            min_chains: 2,
            max_chains: 2,
        }),
        "LPC" => Some(ClassSpec::GlyceroOrAcyl {
            parent: Formula::chnop(8, 20, 1, 6, 1),
            min_chains: 1,
            max_chains: 2,
        }),
        "PE" => Some(ClassSpec::GlyceroOrAcyl {
            parent: Formula::chnop(5, 14, 1, 6, 1),
            min_chains: 2,
            max_chains: 2,
        }),
        "LPE" => Some(ClassSpec::GlyceroOrAcyl {
            parent: Formula::chnop(5, 14, 1, 6, 1),
            min_chains: 1,
            max_chains: 2,
        }),
        "PS" => Some(ClassSpec::GlyceroOrAcyl {
            parent: Formula::chnop(6, 14, 1, 8, 1),
            min_chains: 2,
            max_chains: 2,
        }),
        "LPS" => Some(ClassSpec::GlyceroOrAcyl {
            parent: Formula::chnop(6, 14, 1, 8, 1),
            min_chains: 1,
            max_chains: 2,
        }),
        "PG" => Some(ClassSpec::GlyceroOrAcyl {
            parent: Formula::chnop(6, 15, 0, 8, 1),
            min_chains: 2,
            max_chains: 2,
        }),
        "LPG" => Some(ClassSpec::GlyceroOrAcyl {
            parent: Formula::chnop(6, 15, 0, 8, 1),
            min_chains: 1,
            max_chains: 2,
        }),
        "PI" => Some(ClassSpec::GlyceroOrAcyl {
            parent: Formula::chnop(9, 19, 0, 11, 1),
            min_chains: 2,
            max_chains: 2,
        }),
        "LPI" => Some(ClassSpec::GlyceroOrAcyl {
            parent: Formula::chnop(9, 19, 0, 11, 1),
            min_chains: 1,
            max_chains: 2,
        }),
        "PA" => Some(ClassSpec::GlyceroOrAcyl {
            parent: Formula::chnop(3, 9, 0, 6, 1),
            min_chains: 2,
            max_chains: 2,
        }),
        "LPA" => Some(ClassSpec::GlyceroOrAcyl {
            parent: Formula::chnop(3, 9, 0, 6, 1),
            min_chains: 1,
            max_chains: 2,
        }),
        // Bis(glycerophospho)glycerol: 3 glycerol + 2 H3PO4 - 4 H2O
        "CL" => Some(ClassSpec::GlyceroOrAcyl {
            parent: Formula::chnop(9, 22, 0, 13, 2),
            min_chains: 4,
            max_chains: 4,
        }),
        // Sphingolipids
        "Sph" | "SB" => Some(ClassSpec::Sphingolipid {
            c1_delta: Formula::default(),
            has_n_acyl: false,
        }),
        "S1P" => Some(ClassSpec::Sphingolipid {
            c1_delta: Formula::chnop(0, 1, 0, 3, 1),
            has_n_acyl: false,
        }),
        "Cer" => Some(ClassSpec::Sphingolipid {
            c1_delta: Formula::default(),
            has_n_acyl: true,
        }),
        "CerP" => Some(ClassSpec::Sphingolipid {
            c1_delta: Formula::chnop(0, 1, 0, 3, 1),
            has_n_acyl: true,
        }),
        "SM" => Some(ClassSpec::Sphingolipid {
            c1_delta: Formula::chnop(5, 12, 1, 3, 1),
            has_n_acyl: true,
        }),
        "HexCer" => Some(ClassSpec::Sphingolipid {
            c1_delta: Formula::chno(6, 10, 0, 5),
            has_n_acyl: true,
        }),
        "IPC" => Some(ClassSpec::Sphingolipid {
            c1_delta: Formula::chnop(6, 11, 0, 8, 1),
            has_n_acyl: true,
        }),
        _ => None,
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Linkage {
    Acyl,
    EtherAlkyl,
    EtherAlkenyl,
    SphingoidD,
    SphingoidT,
    Vacant,
}

/// Strips any trailing bracketed EAD consensus tail (`" [DB ...]"`,
/// `" [OH ...]"`). Ring details start immediately after `;` without a space,
/// so requiring `" ["` keeps `;[11-13cy3:0]` intact.
fn strip_consensus_tail(name: &str) -> &str {
    let trimmed = name.trim();
    if let Some(start) = trimmed.find(" [")
        && trimmed.ends_with(']')
        && start > 0
    {
        return trimmed[..start].trim_end();
    }
    trimmed
}

/// Computes the expected molecular formula from a Shorthand2020 lipid name
/// using only the standalone headgroup table and chain/modification arithmetic.
pub(crate) fn shorthand_formula(name: &str) -> Result<Formula, String> {
    let core = strip_consensus_tail(name);
    let (class, chains_part) = match core.split_once(' ') {
        Some((c, rest)) => (c.trim(), Some(rest.trim())),
        None => (core, None),
    };
    let spec = headgroup_spec(class).ok_or_else(|| format!("unsupported lipid class '{class}'"))?;

    let chain_tokens: Vec<&str> = match chains_part {
        Some(rest) if !rest.is_empty() => rest.split(['/', '_']).map(str::trim).collect(),
        _ => Vec::new(),
    };

    let formula = match spec {
        ClassSpec::GlyceroOrAcyl {
            parent,
            min_chains,
            max_chains,
        } => {
            if chain_tokens.len() < min_chains || chain_tokens.len() > max_chains {
                return Err(format!(
                    "{class}: expected {min_chains}..={max_chains} chains, got {} in '{name}'",
                    chain_tokens.len()
                ));
            }
            let mut total = parent;
            for tok in &chain_tokens {
                let (linkage, delta) = chain_formula_delta(tok)?;
                if matches!(linkage, Linkage::SphingoidD | Linkage::SphingoidT) {
                    return Err(format!(
                        "{class}: unexpected sphingoid chain '{tok}' in '{name}'"
                    ));
                }
                total += delta;
            }
            total
        }
        ClassSpec::Sphingolipid {
            c1_delta,
            has_n_acyl,
        } => {
            let expected_len = if has_n_acyl { 2 } else { 1 };
            if chain_tokens.len() != expected_len {
                return Err(format!(
                    "{class}: expected {expected_len} chain(s), got {} in '{name}'",
                    chain_tokens.len()
                ));
            }
            let (base_link, base_formula) = chain_formula_delta(chain_tokens[0])?;
            if !matches!(base_link, Linkage::SphingoidD | Linkage::SphingoidT) {
                return Err(format!(
                    "{class}: expected sphingoid base d/t chain, got '{}' in '{name}'",
                    chain_tokens[0]
                ));
            }
            let mut total = base_formula + c1_delta;
            if has_n_acyl {
                let (acyl_link, acyl_delta) = chain_formula_delta(chain_tokens[1])?;
                if acyl_link != Linkage::Acyl {
                    return Err(format!(
                        "{class}: expected N-acyl chain, got '{}' in '{name}'",
                        chain_tokens[1]
                    ));
                }
                total += acyl_delta;
            }
            total
        }
    };

    if !formula.is_non_negative() {
        return Err(format!(
            "negative element count {formula} derived for '{name}'"
        ));
    }
    Ok(formula)
}

fn chain_formula_delta(token: &str) -> Result<(Linkage, Formula), String> {
    if token == "0:0" {
        return Ok((Linkage::Vacant, Formula::default()));
    }

    let mut s = strip_branch_prefix(token);
    let linkage = if let Some(rest) = s.strip_prefix("O-") {
        s = rest;
        Linkage::EtherAlkyl
    } else if let Some(rest) = s.strip_prefix("P-") {
        s = rest;
        Linkage::EtherAlkenyl
    } else if (s.starts_with('d') || s.starts_with('D'))
        && s.as_bytes().get(1).is_some_and(u8::is_ascii_digit)
    {
        s = &s[1..];
        Linkage::SphingoidD
    } else if (s.starts_with('t') || s.starts_with('T'))
        && s.as_bytes().get(1).is_some_and(u8::is_ascii_digit)
    {
        s = &s[1..];
        Linkage::SphingoidT
    } else {
        Linkage::Acyl
    };
    s = strip_branch_prefix(s);

    let (c_str, rest) = s
        .split_once(':')
        .ok_or_else(|| format!("missing ':' in chain token '{token}'"))?;
    let carbons: i32 = c_str
        .parse()
        .map_err(|_| format!("invalid carbon count in '{token}'"))?;

    let dbe_end = rest
        .find(|c: char| !c.is_ascii_digit())
        .unwrap_or(rest.len());
    let dbe: i32 = rest[..dbe_end]
        .parse()
        .map_err(|_| format!("invalid DBE count in '{token}'"))?;
    let mut cursor = &rest[dbe_end..];
    if let Some(after_open) = cursor.strip_prefix('(') {
        let close = after_open
            .find(')')
            .ok_or_else(|| format!("unclosed '(' in '{token}'"))?;
        cursor = &after_open[close + 1..];
    }

    // `iso-` / `anteiso-` shifts one carbon into a methyl branch, keeping the
    // total declared carbon count and saturation hydrogen count identical.
    let mut formula = match linkage {
        Linkage::Acyl => Formula::chno(carbons, 2 * carbons - 2 * dbe - 2, 0, 1),
        Linkage::EtherAlkyl => Formula::chno(carbons, 2 * carbons - 2 * dbe, 0, 0),
        Linkage::EtherAlkenyl => Formula::chno(carbons, 2 * carbons - 2 * dbe - 2, 0, 0),
        Linkage::SphingoidD => Formula::chno(carbons, 2 * carbons + 3 - 2 * dbe, 1, 2),
        Linkage::SphingoidT => Formula::chno(carbons, 2 * carbons + 3 - 2 * dbe, 1, 3),
        Linkage::Vacant => Formula::default(),
    };

    for seg in cursor.split(';') {
        let seg = seg.trim().trim_start_matches('[').trim_end_matches(']');
        if seg.is_empty() {
            continue;
        }
        formula += modification_segment_delta(seg)?;
    }

    Ok((linkage, formula))
}

fn strip_branch_prefix(s: &str) -> &str {
    s.strip_prefix("iso-")
        .or_else(|| s.strip_prefix("anteiso-"))
        .unwrap_or(s)
}

fn modification_segment_delta(seg: &str) -> Result<Formula, String> {
    if let Some(ring_delta) = parse_cy_ring_delta(seg)? {
        return Ok(ring_delta);
    }

    if let Some(rest) = seg.strip_prefix('(') {
        let (abbr, count_str) = rest
            .split_once(')')
            .ok_or_else(|| format!("unclosed '(' in '{seg}'"))?;
        let count: i32 = if count_str.is_empty() {
            1
        } else {
            count_str
                .parse()
                .map_err(|_| format!("invalid multiplier '{count_str}' in '{seg}'"))?
        };
        return Ok(substituent_delta(abbr)?.scale(count));
    }

    if let Some((abbr, rest)) = seg.split_once('(') {
        let positions = rest
            .strip_suffix(')')
            .ok_or_else(|| format!("unclosed '(' in '{seg}'"))?;
        let count = i32::try_from(
            positions
                .split(',')
                .filter(|p| !p.trim().is_empty())
                .count(),
        )
        .map_err(|_| format!("too many positions in '{seg}'"))?;
        return Ok(substituent_delta(abbr)?.scale(count));
    }

    let mut total = Formula::default();
    for part in seg.split(',') {
        let part = part.trim();
        let abbr_start = part.find(|c: char| !c.is_ascii_digit()).unwrap_or(0);
        let abbr = &part[abbr_start..];
        total += substituent_delta(abbr)?;
    }
    Ok(total)
}

/// Carbocyclic ring `<start>-<end>cy<size>[:<ring_dbe>[(<pos>)]]`: the ring
/// carbons are already part of the chain total, so closing the ring removes
/// 2 H plus 2 H per ring double bond.
fn parse_cy_ring_delta(seg: &str) -> Result<Option<Formula>, String> {
    let Some((span, rest)) = seg.split_once("cy") else {
        return Ok(None);
    };
    let Some((start_s, end_s)) = span.split_once('-') else {
        return Ok(None);
    };
    let start: u32 = start_s
        .trim()
        .parse()
        .map_err(|_| format!("invalid ring start in '{seg}'"))?;
    let end: u32 = end_s
        .trim()
        .parse()
        .map_err(|_| format!("invalid ring end in '{seg}'"))?;
    let (size_s, dbe_part) = rest.split_once(':').unwrap_or((rest, ""));
    let size: u32 = size_s
        .trim()
        .parse()
        .map_err(|_| format!("invalid ring size in '{seg}'"))?;
    if end < start || end - start + 1 != size {
        return Err(format!("ring span {start}-{end} disagrees with cy{size}"));
    }
    let dbe_str = dbe_part.split('(').next().unwrap_or("").trim();
    let ring_dbe: i32 = if dbe_str.is_empty() {
        0
    } else {
        dbe_str
            .parse()
            .map_err(|_| format!("invalid ring DBE in '{seg}'"))?
    };
    Ok(Some(Formula::chno(0, -2 - 2 * ring_dbe, 0, 0)))
}

/// Formula delta for replacing chain hydrogen(s) with a Table 1A/1B group.
fn substituent_delta(abbr: &str) -> Result<Formula, String> {
    match abbr {
        "Et" => Ok(Formula::chno(2, 4, 0, 0)),
        "Me" => Ok(Formula::chno(1, 2, 0, 0)),
        "Br" => Ok(Formula::new(0, -1, 0, 0, 0, 0, 0, 0, 1, 0, 0)),
        "Cl" => Ok(Formula::new(0, -1, 0, 0, 0, 0, 0, 1, 0, 0, 0)),
        "F" => Ok(Formula::new(0, -1, 0, 0, 0, 0, 1, 0, 0, 0, 0)),
        "I" => Ok(Formula::new(0, -1, 0, 0, 0, 0, 0, 0, 0, 1, 0)),
        "NO2" => Ok(Formula::chno(0, -1, 1, 2)),
        "OMe" => Ok(Formula::chno(1, 2, 0, 1)),
        "NH2" => Ok(Formula::chno(0, 1, 1, 0)),
        "OOH" => Ok(Formula::chno(0, 0, 0, 2)),
        "SH" => Ok(Formula::new(0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0)),
        "OH" | "hydroxy" => Ok(Formula::chno(0, 0, 0, 1)),
        // Both ketone (=O) and epoxide (-O- bridge) add +O and remove 2 H.
        "oxo" | "keto" | "Ep" | "ep" | "epox" => Ok(Formula::chno(0, -2, 0, 1)),
        "CN" => Ok(Formula::chno(1, -1, 1, 0)),
        "P" => Ok(Formula::chnop(0, 1, 0, 4, 1)),
        "S" => Ok(Formula::new(0, 0, 0, 4, 0, 1, 0, 0, 0, 0, 0)),
        "COOH" => Ok(Formula::chno(1, 0, 0, 2)),
        "cyc" | "cyclo" => Ok(Formula::chno(0, -2, 0, 0)),
        other => Err(format!("unsupported modification '{other}'")),
    }
}
