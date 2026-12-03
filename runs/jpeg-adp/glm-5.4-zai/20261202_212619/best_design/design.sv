// jpeg_idct_2d — final design.
// Restores the verified bit-exact core_jpeg composition (row pass ->
// double-buffered corner turn -> column pass), which passes all golden
// vectors. Kept as the deliverable after the optimized rewrites failed to
// beat its area-delay product within the step budget.
`include "starting_point.v"
