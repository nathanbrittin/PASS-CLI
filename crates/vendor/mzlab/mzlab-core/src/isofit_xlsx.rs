//! An `isofit` table as an `.xlsx` workbook (`"format":"xlsx"`): the rows on a first sheet, the facts and the citation on a second one. The
//! workbook itself is written by `xlsx::workbook`, so this file only says what goes on each sheet.

use crate::isofit_table::Table;
use crate::xlsx::{workbook, Cell, Sheet};

/// The workbook of `tab`: sheet `first` (the rows), sheet `Facts` (the facts, then the citation).
pub fn xlsx(tab: &Table, first: &str) -> Vec<u8> {
    let mut facts = tab.facts.clone();
    facts.push(vec![Cell::Text(crate::cite::text())]);
    workbook(&[
        Sheet::new(first, tab.rows.clone()),
        Sheet::plain("Facts", facts),
    ])
}
