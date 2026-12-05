//! An implementation of exact-cover solving algorithm X, for small problems.
//!
//! This handles no more than u16::MAX links in total. It is however decently fast by absence of
//! bounds checks in all of its core loops. Its resources are enough to solve, for instance, Sudoku.
//! See the tests in the source code.
use alloc::{boxed::Box, vec::Vec};

/// Iterate over solutions of a built exact cover problem.
pub struct Solver {
    arena: Box<[Node; u16::MAX as usize + 1]>,
    row_ptr: Vec<u16>,
    /// the out-of-node data for a column.
    num_columns: u16,
    num_constraints: u16,
    /// Nodes that had are temporarily unlinked from the main matrix.
    node_stack: Vec<u16>,
    iter: u16,
    /// Number of iteration steps left.
    gas: u32,
}

/// An exact-cover problem with possible choices, each covering some constraints and options.
///
/// The solver will assume that all methods are idempotent while a shared reference is held. Most
/// importantly, the indices consumed by and returned from [`Self::constraints_of_choice`] and
/// [`Self::options_of_choice`] should be in some canonical form.
///
/// The sum of number of constraints, number of options, number of choices, and true-ish entries in
/// the constraint matrix must not exceed `u16::MAX`.
///
/// ## Interface design
///
/// This low level interface is admittedly clunky, sometimes. It's really only optimal for querying
/// a sparse matrix. It's straightforward to implemented for compressed row storage (CRS) bool
/// matrices. We don't want to require that full form, however, since many problems can construct
/// such a matrix lazily. In that case the construction is often more awkward.
///
/// An alternative design would use iterators. That in general is however unergonomic in the type
/// system since we need either associated generic types or for implementing types to box all their
/// iterators behind a `dyn-Iterator`. Admittedly it would relax the interface a little bit. Here we
/// require that each row can be constructed on-demand which might not be simple in general
/// (consider writing an adapter from the iterator interface). However, memory for a bool-CRS is not
/// a big concern next to our own node matrix and the length constraints.
pub trait ConstraintMatrix {
    /// Necessary and unique constraints.
    fn num_constraints(&self) -> u16;

    /// Constraints that need not be fulfilled for a solution, still require uniqueness.
    fn num_options(&self) -> u16 {
        0
    }

    /// Number of rows, individual choices that can be made.
    ///
    /// The solver will query the constraints and options of each choice by their canonical index.
    fn num_choices(&self) -> u16;

    /// Write all the fulfilled constraints of the choice `c` to the vector.
    fn constraints_of_choice(&self, c: u16, _: &mut Vec<u16>);

    /// Write all the fulfilled options of the choice `c` to the vector.
    fn options_of_choice(&self, _: u16, _: &mut Vec<u16>) {}
}

impl Solver {
    /// Create a new solver for the given exact-cover problem.
    pub fn new(matrix: &dyn ConstraintMatrix) -> Self {
        // We use `from_iter` to ensure this is allocated and then filled, not a stack allocation.
        let mut arena: Box<[Node; u16::MAX as usize + 1]> =
            Box::from_iter(core::iter::repeat_n(Node::default(), u16::MAX as usize + 1))
                .try_into()
                .unwrap();

        let constraints = matrix.num_constraints();
        let options = matrix.num_options();

        let cols = usize::from(constraints) + usize::from(options);
        let rows = usize::from(matrix.num_choices());

        let mut buf = Vec::with_capacity((constraints + options) as usize);
        let mut last_of_col: Vec<u16> = (0..cols as u16).collect();

        for idx in 0..=cols as u16 {
            let node = &mut arena[usize::from(idx)];
            node.row = 0;
            node.col = idx;
            node.right = idx.wrapping_add(1);
            node.left = idx.wrapping_sub(1);
        }

        // The node at `col` will serve as root of the column list, that is never removed!
        // We are at a successful end if the first column is at least `constraints`, then we known
        // we only have optional constraints left (or have the end marker).
        arena[0].left = cols as u16;
        arena[cols].right = 0;

        let mut iter = cols as u16 + 1;
        let mut row_ptr = Vec::with_capacity(rows);

        for r in 0..rows as u16 {
            matrix.constraints_of_choice(r, &mut buf);
            let start_of_row = iter;

            for col in buf.drain(..) {
                assert!(col < constraints);
                let top = last_of_col[usize::from(col)];
                arena[usize::from(top)].bot = iter;
                let node = &mut arena[usize::from(iter)];
                node.row = r;
                node.col = col;
                node.top = top;
                last_of_col[usize::from(col)] = iter;
                iter = iter.strict_add(1);
            }

            matrix.options_of_choice(r, &mut buf);
            for col in buf.drain(..) {
                assert!(col < options);
                let top = last_of_col[usize::from(col + constraints)];
                arena[usize::from(top)].bot = iter;
                let node = &mut arena[usize::from(iter)];
                node.row = r;
                node.col = col + constraints;
                node.top = top;
                last_of_col[usize::from(col + constraints)] = iter;
                iter = iter.strict_add(1);
            }

            // Add a trailing row block. This is never removed.
            arena[usize::from(iter)] = Node {
                bot: iter,
                top: iter,
                col: cols as u16,
                row: r,
                left: 0,
                right: 0,
            };

            let row_trailer = iter;
            row_ptr.push(row_trailer);
            iter = iter.strict_add(1);

            for idx in start_of_row..=row_trailer {
                let node = &mut arena[usize::from(idx)];
                node.right = idx.wrapping_add(1);
                node.left = idx.wrapping_sub(1);
                node.row = r;
            }

            arena[usize::from(start_of_row)].left = row_trailer;
            arena[usize::from(row_trailer)].right = start_of_row;
        }

        for idx in 0..cols as u16 {
            let header = &mut arena[usize::from(idx)];
            let footer = last_of_col[usize::from(idx)];
            header.top = footer;
            arena[usize::from(footer)].bot = idx;
        }

        Solver {
            arena,
            num_columns: cols as u16,
            num_constraints: constraints,
            node_stack: Vec::with_capacity(usize::from(constraints)),
            row_ptr,
            iter: 0,
            gas: u32::MAX,
        }
    }

    /// Select a row in the constraint matrix that *must* be selected in a solution.
    ///
    /// You could just provide a different constraint matrix of course but why the work when it can
    /// be done by the solver instance. This will not verify if the row's constraints and options
    /// overlap with any other preset rows.
    pub fn preset_row(&mut self, row: u16) {
        let head = self.row_ptr[usize::from(row)];
        let node = self.arena[usize::from(head)].right;
        self.select_row_node(node);
        self.reset_iteration();
    }

    /// Undo [`Self::preset_row`].
    ///
    /// This must be done in FIFO order, otherwise behavior is not specified.
    pub fn unset_row(&mut self, row: u16) {
        let head = self.row_ptr[usize::from(row)];
        let node = self.arena[usize::from(head)].right;
        self.unselect_row_node(node);
        self.reset_iteration();
    }

    /// Restart iteration from the first column again.
    pub fn reset_iteration(&mut self) {
        self.node_stack.clear();
        self.iter = self.arena[usize::from(self.num_columns)].right;
    }

    /// Check if the current iteration state refers to a solution.
    pub fn current_solution(&self) -> Option<Solution<'_>> {
        let next_col = self.arena[usize::from(self.iter)].col;
        if next_col >= self.num_constraints {
            Some(Solution { inner: self })
        } else {
            None
        }
    }

    /// Step towards the solution.
    ///
    /// Note that this attempts to take at least one step and yields the solution after one or
    /// multiple steps. If the presets ([`Self::preset_row`]) already solve the problem then no
    /// solution is ever stepped *into* so this will immediately return `None`.
    ///
    /// This will return `None` if we run out of fuel (see [`Self::set_iteration_fuel`]) or if there
    /// are no more solutions. Check [`Self::iteration_fuel`].
    pub fn iterate_solution(&mut self) -> Option<Solution<'_>> {
        loop {
            let low = self.gas.checked_sub(1)?;

            self.gas = low;

            if self.next()? {
                return Some(Solution { inner: self });
            }
        }
    }

    /// Limit the number of iteration steps that can be taken.
    ///
    /// See [`Self::iterate_solution`].
    pub fn set_iteration_fuel(&mut self, gas: u32) {
        self.gas = gas;
    }

    /// Return the current maximum number of iteration steps.
    ///
    /// See [`Self::iterate_solution`].
    pub fn iteration_fuel(&self) -> u32 {
        self.gas
    }

    fn next(&mut self) -> Option<bool> {
        let next_col_candidate = self.arena[usize::from(self.iter)].bot;
        let end_of_column = next_col_candidate < self.num_columns;
        let end_of_constraints = self.arena[usize::from(self.iter)].col >= self.num_constraints;

        if end_of_column || end_of_constraints {
            let prior_column_selection = self.node_stack.pop()?;
            self.unselect_row_node(prior_column_selection);
            self.iter = prior_column_selection;
            return Some(false);
        }

        self.select_row_node(next_col_candidate);
        self.node_stack.push(next_col_candidate);

        let next_col = self.arena[usize::from(self.num_columns)].right;
        let is_solution = next_col >= self.num_constraints;
        self.iter = next_col;

        Some(is_solution)
    }

    fn select_row_node(&mut self, node: u16) {
        // dbg!(("Select", node));
        self.remove_row_from(node);

        let mut riter = node;
        loop {
            let rnode = self.arena[usize::from(riter)];

            // Except for the trailing row-list node, remove the column and all rows with the same
            // column. FIXME: we could maybe do this more neatly? We have removed the row that is
            // being iterated here just before and so can enter all column lists from the middle
            // instead of the header. This might avoid special treatment of the row header? Then
            // again that does not have a column header and so breaks assumptions that the row's
            // entry is not a simple 1-loop which is complicated by itself..
            if rnode.col < self.num_columns {
                self.remove_col_from(rnode.col);

                let mut citer = self.arena[usize::from(rnode.col)].bot;
                loop {
                    if citer == rnode.col {
                        break;
                    }

                    let cnode = self.arena[usize::from(citer)];

                    if cnode.right != cnode.left {
                        self.remove_row_from(cnode.right);
                    }

                    citer = cnode.bot;
                }
            }

            if rnode.right == node {
                break;
            }

            riter = rnode.right;
        }

        // dbg!(("Selected", node));
    }

    fn unselect_row_node(&mut self, node: u16) {
        // dbg!(("Unselect", node));
        let mut riter = self.arena[usize::from(node)].left;

        loop {
            let rnode = self.arena[usize::from(riter)];

            if rnode.col < self.num_columns {
                let mut citer = self.arena[usize::from(rnode.col)].bot;
                loop {
                    if citer == rnode.col {
                        break;
                    }

                    let cnode = self.arena[usize::from(citer)];

                    if cnode.right != cnode.left {
                        self.restore_row_from(cnode.right);
                    }

                    citer = cnode.bot;
                }

                self.restore_col_from(rnode.col);
            }

            if riter == node {
                break;
            }

            riter = rnode.left;
        }

        self.restore_row_from(node);
        // dbg!(("Unselected", node));
    }

    fn remove_col_from(&mut self, start: u16) {
        // dbg!(("Delete col", start));
        let col = self.arena[usize::from(start)].col;

        let mut iter = start;
        loop {
            let node = self.arena[usize::from(iter)];
            debug_assert_eq!(node.col, col);

            self.arena[usize::from(node.left)].right = node.right;
            self.arena[usize::from(node.right)].left = node.left;

            if node.bot == start {
                break;
            }

            iter = node.bot;
        }

        // dbg!(("Deleted col", start));
    }

    fn restore_col_from(&mut self, start: u16) {
        // dbg!(("Restore col", start));
        let mut iter = start;
        loop {
            let node = self.arena[usize::from(iter)];

            self.arena[usize::from(node.left)].right = iter;
            self.arena[usize::from(node.right)].left = iter;

            if node.bot == start {
                break;
            }

            iter = node.bot;
        }

        // dbg!(("Restored col", start));
    }

    fn remove_row_from(&mut self, start: u16) {
        let mut iter = start;
        loop {
            let node = self.arena[usize::from(iter)];

            self.arena[usize::from(node.top)].bot = node.bot;
            self.arena[usize::from(node.bot)].top = node.top;

            if node.right == start {
                break;
            }

            iter = node.right;
        }
    }

    fn restore_row_from(&mut self, start: u16) {
        let mut iter = start;
        loop {
            let node = self.arena[usize::from(iter)];

            self.arena[usize::from(node.top)].bot = iter;
            self.arena[usize::from(node.bot)].top = iter;

            if node.right == start {
                break;
            }

            iter = node.right;
        }
    }
}

/// A borrow of a solver, in a solution state.
pub struct Solution<'lt> {
    inner: &'lt Solver,
}

impl<'lt> Solution<'lt> {
    /// Return an iterator over the choices indices that are selected in this solution.
    pub fn choices(&self) -> impl Iterator<Item = u16> + use<'_, 'lt> {
        self.inner
            .node_stack
            .iter()
            .map(|&node| self.inner.arena[usize::from(node)].row)
    }
}

#[derive(Clone, Copy, Default, Debug)]
struct Node {
    // The row index of this node.
    row: u16,
    // The column index of this node.
    col: u16,
    top: u16,
    bot: u16,
    left: u16,
    right: u16,
}

#[test]
fn satisfy_xor() {
    struct Xor;

    impl ConstraintMatrix for Xor {
        fn num_constraints(&self) -> u16 {
            1
        }

        fn num_choices(&self) -> u16 {
            2
        }

        fn constraints_of_choice(&self, _: u16, out: &mut Vec<u16>) {
            out.push(0);
        }
    }

    let mut solver = Solver::new(&Xor);
    let first = solver
        .iterate_solution()
        .unwrap()
        .choices()
        .collect::<Vec<_>>();
    assert_eq!(first.as_slice(), [0]);

    let second = solver
        .iterate_solution()
        .unwrap()
        .choices()
        .collect::<Vec<_>>();
    assert_eq!(second.as_slice(), [1]);
    assert!(solver.iterate_solution().is_none());

    {
        let mut solver = Solver::new(&Xor);
        solver.preset_row(0);
        assert!(solver.current_solution().is_some());
        assert!(solver.iterate_solution().is_none());
    }

    {
        let mut solver = Solver::new(&Xor);
        solver.preset_row(1);
        assert!(solver.current_solution().is_some());
        assert!(solver.iterate_solution().is_none());
    }
}

#[test]
fn satisfy_and() {
    struct Xor;

    impl ConstraintMatrix for Xor {
        fn num_constraints(&self) -> u16 {
            2
        }

        fn num_choices(&self) -> u16 {
            2
        }

        fn constraints_of_choice(&self, c: u16, out: &mut Vec<u16>) {
            out.push(c);
        }
    }

    let mut solver = Solver::new(&Xor);
    let first = solver
        .iterate_solution()
        .unwrap()
        .choices()
        .collect::<Vec<_>>();
    assert_eq!(first.as_slice(), [0, 1]);
    assert!(solver.iterate_solution().is_none());
}

#[test]
fn soduko_verifier() {
    struct Sudoku;

    impl ConstraintMatrix for Sudoku {
        fn num_constraints(&self) -> u16 {
            // A number-in-a-cell occupied a cell, and that number in each of the row, column,
            // square set for a total of 4 per choice; 324 constraints fulfilled in total when the
            // Sudoku is filled. But also there are 81 cells and 27 sets of 9 required choices, also
            // 324.
            81 + 27 * 9
        }

        fn num_choices(&self) -> u16 {
            // Each cell might be occupied by any number.
            81 * 9
        }

        fn constraints_of_choice(&self, c: u16, out: &mut Vec<u16>) {
            let num = c % 9;
            let cell = c / 9;

            let row = cell / 9;
            let col = cell % 9;

            let box_idx = (row / 3) * 3 + col / 3;

            out.push(cell);
            out.push(81 + 9 * row + num);
            out.push(162 + 9 * col + num);
            out.push(243 + 9 * box_idx + num);
        }
    }

    {
        // Blank sudoko has a solution of course..
        let mut solver = Solver::new(&Sudoku);
        let _solve = solver.iterate_solution().unwrap();
    }

    struct Given {
        cell: (u16, u16),
        num: u8,
    }

    {
        #[rustfmt::skip]
        let given = [
            Given { cell: (0, 0), num: 8 },
            Given { cell: (1, 2), num: 3 },
            Given { cell: (1, 3), num: 6 },
            Given { cell: (2, 1), num: 7 },
            Given { cell: (2, 4), num: 9 },
            Given { cell: (2, 7), num: 2 },
            Given { cell: (3, 1), num: 5 },
            Given { cell: (3, 5), num: 7 },
            Given { cell: (4, 4), num: 4 },
            Given { cell: (4, 5), num: 5 },
            Given { cell: (4, 6), num: 7 },
            Given { cell: (5, 3), num: 1 },
            Given { cell: (5, 7), num: 3 },
            Given { cell: (6, 2), num: 1 },
            Given { cell: (6, 6), num: 6 },
            Given { cell: (6, 7), num: 8 },
            Given { cell: (7, 2), num: 8 },
            Given { cell: (7, 3), num: 5 },
            Given { cell: (7, 6), num: 1 },
            Given { cell: (8, 1), num: 9 },
            Given { cell: (8, 6), num: 4 },
        ];

        let mut solver = Solver::new(&Sudoku);

        for given in &given {
            let (row, col) = given.cell;
            let num_idx = given.num.strict_sub(1);
            let choice = 9 * (9 * row + col) + u16::from(num_idx);
            solver.preset_row(choice);
        }

        let _solve = solver.iterate_solution().unwrap();
    }
}

#[test]
fn satisfy_with_options() {
    struct Matrix;

    impl ConstraintMatrix for Matrix {
        fn num_constraints(&self) -> u16 {
            2
        }

        fn num_options(&self) -> u16 {
            1
        }

        fn num_choices(&self) -> u16 {
            4
        }

        fn constraints_of_choice(&self, c: u16, out: &mut Vec<u16>) {
            // Constraints satisfied by half the choices.
            out.push(c / 2);
        }

        fn options_of_choice(&self, c: u16, out: &mut Vec<u16>) {
            // Choices 0 and 2 overlap.
            if c == 0 || c == 2 {
                out.push(0);
            }
        }
    }

    let mut solver = Solver::new(&Matrix);

    let mut solutions = Vec::new();

    while let Some(solution) = solver.iterate_solution() {
        let mut choices = solution.choices().collect::<Vec<_>>();
        choices.sort_unstable();
        solutions.push(choices);
    }

    solutions.sort_unstable();

    assert_eq!(
        solutions,
        [
            // [0, 2] is not a valid solution.
            [0, 3], // option is covered by choice 0.
            [1, 2], // option is covered by choice 2.
            [1, 3], // option is not covered at all.
        ],
    );
}
