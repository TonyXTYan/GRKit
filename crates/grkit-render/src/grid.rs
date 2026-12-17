//! A dense cell grid of points that keeps, within each cell, the order the points were added (a stable counting
//! sort), so lookups visit points in the same order as the Node renderers' `Map` of arrays.

/// Points bucketed by cell, compressed-row.
pub struct Grid<T> {
    lo: [i64; 3],
    dim: [i64; 3],
    start: Vec<u32>,
    items: Vec<T>,
}

impl<T: Copy> Grid<T> {
    /// Bucket `pts` by the cell `floor(x / cell)`, `floor(z / cell)` of `xz(p)` (a 2-D grid).
    pub fn build2<F: Fn(&T) -> (f64, f64)>(pts: &[T], cell: f64, xz: F) -> Grid<T> {
        Self::build(pts, |p| {
            let (x, z) = xz(p);
            [(x / cell).floor() as i64, 0, (z / cell).floor() as i64]
        })
    }

    /// Bucket `pts` by the integer cell `cell_of(p)`.
    pub fn build<F: Fn(&T) -> [i64; 3]>(pts: &[T], cell_of: F) -> Grid<T> {
        let cells: Vec<[i64; 3]> = pts.iter().map(&cell_of).collect();
        let mut lo = [i64::MAX; 3];
        let mut hi = [i64::MIN; 3];
        for c in &cells {
            for k in 0..3 {
                lo[k] = lo[k].min(c[k]);
                hi[k] = hi[k].max(c[k]);
            }
        }
        if cells.is_empty() {
            lo = [0; 3];
            hi = [-1; 3];
        }
        let dim = [hi[0] - lo[0] + 1, hi[1] - lo[1] + 1, hi[2] - lo[2] + 1];
        let nc = (dim[0].max(0) * dim[1].max(0) * dim[2].max(0)) as usize;
        let idx = |c: &[i64; 3]| {
            (((c[0] - lo[0]) * dim[1] + (c[1] - lo[1])) * dim[2] + (c[2] - lo[2])) as usize
        };
        let mut start = vec![0u32; nc + 1];
        for c in &cells {
            start[idx(c) + 1] += 1;
        }
        for i in 0..nc {
            start[i + 1] += start[i];
        }
        let mut fill: Vec<u32> = start[..nc].to_vec();
        let mut items: Vec<Option<T>> = vec![None; pts.len()];
        for (p, c) in pts.iter().zip(&cells) {
            let k = idx(c);
            items[fill[k] as usize] = Some(*p);
            fill[k] += 1;
        }
        Grid {
            lo,
            dim,
            start,
            items: items.into_iter().map(|x| x.unwrap()).collect(),
        }
    }

    /// The points in cell `(i, j, k)` (empty outside the grid).
    #[inline]
    pub fn cell(&self, i: i64, j: i64, k: i64) -> &[T] {
        let (a, b, c) = (i - self.lo[0], j - self.lo[1], k - self.lo[2]);
        if a < 0 || b < 0 || c < 0 || a >= self.dim[0] || b >= self.dim[1] || c >= self.dim[2] {
            return &[];
        }
        let n = ((a * self.dim[1] + b) * self.dim[2] + c) as usize;
        &self.items[self.start[n] as usize..self.start[n + 1] as usize]
    }

    /// The points in 2-D cell `(i, k)`.
    #[inline]
    pub fn cell2(&self, i: i64, k: i64) -> &[T] {
        self.cell(i, 0, k)
    }
}
