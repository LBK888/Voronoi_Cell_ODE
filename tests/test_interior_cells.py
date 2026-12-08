import unittest

import numpy as np
from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.figure import Figure
from scipy.spatial import ConvexHull

from voronoi_animation import VoronoiAnimator
from voronoi_grid import VoronoiGrid


def regular_grid(n=5):
    return np.array([(x, y) for y in range(n) for x in range(n)], dtype=float)


class InteriorCellTests(unittest.TestCase):
    def test_regular_grid_excludes_only_the_perimeter(self):
        grid = VoronoiGrid.from_cells(regular_grid())
        perimeter = {i for i, (x, y) in enumerate(grid.cells) if x in (0, 4) or y in (0, 4)}
        self.assertEqual(grid.get_boundary_cell_indices(), perimeter)
        self.assertEqual(grid.get_inner_cell_indices(), sorted(set(range(25)) - perimeter))

    def test_closed_region_reaching_outside_the_tissue_is_boundary(self):
        corners = [[0., 0.], [2., 0.], [2., 2.], [0., 2.]]
        enclosed = VoronoiGrid.from_cells(corners + [[1., 1.]])
        self.assertEqual(enclosed.get_inner_cell_indices(), [4])
        edge = VoronoiGrid.from_cells(corners + [[1., .2]])
        region = edge.vor.regions[edge.vor.point_region[4]]
        self.assertNotIn(-1, region)              # closed, so the old open-region test missed it
        self.assertEqual(edge.get_inner_cell_indices(), [])

    def test_jittered_tissues_never_count_edge_cells_as_interior(self):
        for shape in ((30, 5), (20, 20)):
            for seed in (3, 11025):
                with self.subTest(shape=shape, seed=seed):
                    state = np.random.get_state()
                    np.random.seed(seed)
                    grid = VoronoiGrid(shape, 1.0, 0.35, 'honeycomb')
                    np.random.set_state(state)
                    column, row = np.divmod(np.arange(len(grid.cells)), shape[1])
                    edge = (column == 0) | (column == shape[0] - 1) | (row == 0) | (row == shape[1] - 1)
                    inner = grid.get_inner_cell_indices()
                    self.assertFalse(edge[inner].any())
                    equations = ConvexHull(grid.cells).equations
                    for index in inner:
                        region = grid.vor.regions[grid.vor.point_region[index]]
                        self.assertTrue(region and -1 not in region)
                        vertices = grid.vor.vertices[region]
                        self.assertTrue((vertices @ equations[:, :2].T + equations[:, 2] <= 1e-9).all())

    @staticmethod
    def viewport(cells):
        grid = VoronoiGrid.from_cells(cells)
        animator = VoronoiAnimator(grid, [np.zeros((len(grid.cells), 1))], cell_positions_history=[grid.cells],
                                   dynamic_range=False)
        figure = Figure()
        FigureCanvasAgg(figure)
        animator._draw_frame(figure.add_subplot(111), 0, None, 'black', 1, 0.5, 0)
        return tuple(animator.xlim), tuple(animator.ylim)

    def test_animation_viewport_uses_the_same_interior_cells(self):
        self.assertEqual(self.viewport(regular_grid()), ((1.0, 3.0), (1.0, 3.0)))

    def test_single_interior_cell_shows_the_whole_tissue(self):
        cells = [[0., 0.], [2., 0.], [2., 2.], [0., 2.], [1., 1.]]
        self.assertEqual(self.viewport(cells), ((0.0, 2.0), (0.0, 2.0)))


if __name__ == '__main__':
    unittest.main()
