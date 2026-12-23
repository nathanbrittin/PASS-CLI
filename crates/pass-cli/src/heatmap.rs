//! Similarity heatmap with retention-time axes, colour bar and a TIC or BPI
//! trace of the same MS level aligned to each axis.
//!
//! The matrix is `side x side` cells, `side = min(n, PLOT_PX)`; spectrum `i`
//! falls into cell [`pixel_of`]`(i, n, side)`. Cells and trace share that
//! mapping, so they stay aligned at every size.

use crate::config::{ImageFormat, Trace};
use pass_core::tile::pixel_of;
use pass_core::{color, SpectrumMeta};
use plotters::coord::Shift;
use plotters::prelude::*;
use plotters::style::text_anchor::{HPos, Pos, VPos};
use std::path::Path;

/// Side of the matrix area in pixels, and so the largest useful overview.
pub const PLOT_PX: usize = 800;

const PLOT: i32 = PLOT_PX as i32;
const TRACE: i32 = 100;
const GAP: i32 = 8;
const LEFT: i32 = 90;
const TITLE: i32 = 56;
const BOTTOM: i32 = 64;
const BAR_GAP: i32 = 36;
const BAR: i32 = 22;
const RIGHT: i32 = 84;
const SIZE: (u32, u32) = (
    (LEFT + PLOT + GAP + TRACE + BAR_GAP + BAR + RIGHT) as u32,
    (TITLE + TRACE + GAP + PLOT + BOTTOM) as u32,
);
/// Cells whose spectra are all hidden as promiscuous.
const HIDDEN: [u8; 3] = [200, 200, 200];
const BASELINE: RGBColor = RGBColor(190, 190, 190);

pub struct Figure<'a> {
    pub title: String,
    pub subtitle: Option<String>,
    /// Spectra in run order.
    pub meta: &'a [SpectrumMeta],
    /// `side * side` max-pooled scores, row-major.
    pub overview: &'a [f32],
    pub side: usize,
    /// Per spectrum.
    pub hidden: &'a [bool],
    pub lut: &'a [[u8; 3]],
    pub trace: Trace,
    pub smoothing: bool,
}

pub fn save(path: &Path, format: ImageFormat, figure: &Figure) -> Result<(), String> {
    let failed = |e: String| format!("cannot write {}: {e}", path.display());
    match format {
        ImageFormat::Png | ImageFormat::Jpeg => {
            let root = BitMapBackend::new(path, SIZE).into_drawing_area();
            figure
                .draw(&root)
                .and_then(|()| root.present())
                .map_err(|e| failed(e.to_string()))
        }
        ImageFormat::Svg => {
            let mut svg = String::new();
            {
                let root = SVGBackend::with_string(&mut svg, SIZE).into_drawing_area();
                figure
                    .draw(&root)
                    .and_then(|()| root.present())
                    .map_err(|e| failed(e.to_string()))?;
            }
            // plotters writes the invalid media type "png".
            let svg = svg.replace("data:png;base64,", "data:image/png;base64,");
            std::fs::write(path, svg).map_err(|e| failed(e.to_string()))
        }
    }
}

fn moving_average(values: &[f32]) -> Vec<f32> {
    (0..values.len())
        .map(|i| {
            let window = &values[i.saturating_sub(1)..(i + 2).min(values.len())];
            window.iter().sum::<f32>() / window.len() as f32
        })
        .collect()
}

impl Figure<'_> {
    /// Trace value of each matrix cell (maximum over its spectra).
    fn trace_cells(&self) -> Vec<f32> {
        let mut values: Vec<f32> = self
            .meta
            .iter()
            .map(|m| match self.trace {
                Trace::Tic => m.tic,
                Trace::Bpi => m.bpi,
            })
            .collect();
        if self.smoothing {
            values = moving_average(&values);
        }
        let mut cells = vec![0.0f32; self.side];
        for (i, &value) in values.iter().enumerate() {
            let cell = &mut cells[pixel_of(i, self.meta.len(), self.side)];
            *cell = cell.max(value);
        }
        cells
    }

    fn matrix_rgb(&self) -> Vec<u8> {
        let side = self.side;
        let mut hidden = vec![true; side];
        for (i, &h) in self.hidden.iter().enumerate() {
            hidden[pixel_of(i, self.meta.len(), side)] &= h;
        }
        let rgba = color::rasterize(self.overview, self.lut);
        let mut rgb = vec![0; PLOT_PX * PLOT_PX * 3];
        for (y, line) in rgb.as_chunks_mut::<{ PLOT_PX * 3 }>().0.iter_mut().enumerate() {
            let row = y * side / PLOT_PX;
            for (x, pixel) in line.as_chunks_mut::<3>().0.iter_mut().enumerate() {
                let col = x * side / PLOT_PX;
                if hidden[row] || hidden[col] {
                    pixel.copy_from_slice(&HIDDEN);
                } else {
                    let at = (row * side + col) * 4;
                    pixel.copy_from_slice(&rgba[at..at + 3]);
                }
            }
        }
        rgb
    }

    fn draw<DB: DrawingBackend>(
        &self,
        root: &DrawingArea<DB, Shift>,
    ) -> Result<(), DrawingAreaErrorKind<DB::ErrorType>> {
        let font = |size: u32, h: HPos, v: VPos| {
            TextStyle::from(("sans-serif", size).into_font())
                .color(&BLACK)
                .pos(Pos::new(h, v))
        };
        let (x0, y0) = (LEFT, TITLE + TRACE + GAP);
        let n = self.meta.len();

        root.fill(&WHITE)?;
        root.draw(&Text::new(
            self.title.as_str(),
            (x0, 14),
            font(22, HPos::Left, VPos::Top),
        ))?;
        if let Some(subtitle) = &self.subtitle {
            root.draw(&Text::new(subtitle.as_str(), (x0, 40), font(13, HPos::Left, VPos::Top)))?;
        }

        // Matrix.
        root.draw(&Rectangle::new(
            [(x0 - 1, y0 - 1), (x0 + PLOT, y0 + PLOT)],
            BLACK.stroke_width(1),
        ))?;
        let matrix: Option<BitMapElement<(i32, i32)>> =
            BitMapElement::with_owned_buffer((x0, y0), (PLOT as u32, PLOT as u32), self.matrix_rgb());
        if let Some(image) = matrix {
            root.draw(&image)?;
        }

        // Traces: one point per pixel, above and to the right of the matrix.
        let cells = self.trace_cells();
        let max = cells.iter().copied().fold(0.0f32, f32::max);
        let height = |pixel: i32| {
            let value = cells[pixel as usize * self.side / PLOT_PX];
            if max > 0.0 {
                (value / max * TRACE as f32).round() as i32
            } else {
                0
            }
        };
        let (top, right) = (y0 - GAP, x0 + PLOT + GAP);
        root.draw(&PathElement::new(vec![(x0, top), (x0 + PLOT - 1, top)], BASELINE))?;
        root.draw(&PathElement::new(vec![(right, y0), (right, y0 + PLOT - 1)], BASELINE))?;
        root.draw(&PathElement::new(
            (0..PLOT).map(|p| (x0 + p, top - height(p))).collect::<Vec<_>>(),
            BLACK,
        ))?;
        root.draw(&PathElement::new(
            (0..PLOT).map(|p| (right + height(p), y0 + p)).collect::<Vec<_>>(),
            BLACK,
        ))?;
        let corner = right + TRACE / 2;
        root.draw(&Text::new(
            self.trace.name(),
            (corner, TITLE + TRACE / 2 - 10),
            font(15, HPos::Center, VPos::Center),
        ))?;
        root.draw(&Text::new(
            format!("max {max:.2e}"),
            (corner, TITLE + TRACE / 2 + 10),
            font(13, HPos::Center, VPos::Center),
        ))?;

        // Retention-time ticks at evenly spaced spectrum indices.
        let ticks = n.min(6);
        for k in 0..ticks {
            let i = if ticks == 1 { 0 } else { k * (n - 1) / (ticks - 1) };
            let offset = ((2 * i + 1) * PLOT_PX / (2 * n)) as i32;
            let label = format!("{:.2}", self.meta[i].rt_s / 60.0);
            let (x, y) = (x0 + offset, y0 + offset);
            root.draw(&PathElement::new(vec![(x, y0 + PLOT), (x, y0 + PLOT + 5)], BLACK))?;
            root.draw(&Text::new(
                label.clone(),
                (x, y0 + PLOT + 8),
                font(13, HPos::Center, VPos::Top),
            ))?;
            root.draw(&PathElement::new(vec![(x0 - 6, y), (x0 - 1, y)], BLACK))?;
            root.draw(&Text::new(label, (x0 - 9, y), font(13, HPos::Right, VPos::Center)))?;
        }
        let axis = "Retention time (min), spectra in run order";
        root.draw(&Text::new(
            axis,
            (x0 + PLOT / 2, y0 + PLOT + 34),
            font(16, HPos::Center, VPos::Top),
        ))?;
        let rotated = font(16, HPos::Center, VPos::Center).transform(FontTransform::Rotate270);
        root.draw(&Text::new(axis, (22, y0 + PLOT / 2), rotated))?;

        // Colour bar, 1 at the top.
        let bar = right + TRACE + BAR_GAP;
        let mut gradient = Vec::with_capacity(PLOT_PX * BAR as usize * 3);
        for y in 0..PLOT_PX {
            let rgb = self.lut[(PLOT_PX - 1 - y) * (self.lut.len() - 1) / (PLOT_PX - 1)];
            for _ in 0..BAR {
                gradient.extend_from_slice(&rgb);
            }
        }
        root.draw(&Rectangle::new(
            [(bar - 1, y0 - 1), (bar + BAR, y0 + PLOT)],
            BLACK.stroke_width(1),
        ))?;
        let colour_bar: Option<BitMapElement<(i32, i32)>> =
            BitMapElement::with_owned_buffer((bar, y0), (BAR as u32, PLOT as u32), gradient);
        if let Some(image) = colour_bar {
            root.draw(&image)?;
        }
        for step in 0..=5 {
            let y = y0 + (PLOT - 1) * (5 - step) / 5;
            root.draw(&PathElement::new(vec![(bar + BAR, y), (bar + BAR + 4, y)], BLACK))?;
            root.draw(&Text::new(
                format!("{:.1}", f64::from(step) / 5.0),
                (bar + BAR + 8, y),
                font(13, HPos::Left, VPos::Center),
            ))?;
        }
        root.draw(&Text::new(
            "Similarity",
            (bar + BAR / 2, y0 - 10),
            font(14, HPos::Center, VPos::Bottom),
        ))?;
        Ok(())
    }
}
