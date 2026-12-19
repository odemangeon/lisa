"""Numerical artist and optional dependency checks for configured plotting."""

from dataclasses import replace
import ast
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import Mock, patch

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from lisa import Posterior
from lisa.analysis import open_run
from lisa.analysis.plotting import (plot_astrophysical, plot_convergence, plot_corner, plot_marginals,
                                    plot_observed, plot_prediction_band, plot_spline, plot_traces)
from lisa.emcee_tools import explore
from lisa.posterior.core.likelihood.decorrelation.configured_spline import OrderedSpline

from .test_b1b_photometry import _pack
from .test_b2a_spline import spline_fixture, named_point, inputs
from .test_b3a_convergence import _selection, _mixed_selection
from .test_b3a_predictions import _spline_overrides


class StatisticalPlots(unittest.TestCase):
    """Verify ordered coordinates and numerical statistics at the artist boundary."""

    def tearDown(self) -> None:
        plt.close("all")

    def test_traces(self) -> None:
        """Display requested parameter and original walker IDs without new thinning."""
        base = _selection(np.arange(36.).reshape(6, 3, 2), start=5, thin=3)
        selection = replace(base, selection=replace(base.selection, walkers=(8, 2, 5)))
        fig, axes = plt.subplots(2)
        with patch.object(plt, "show", side_effect=AssertionError("automatic display")):
            actual, panels = plot_traces(selection, ["p_1", "p_0"], walkers=[5, 8], axes=axes)
        self.assertIs(actual, fig)
        for ax, slot in zip(panels, (1, 0), strict=True):
            self.assertEqual(ax.get_ylabel(), f"p_{slot} [unit]")
            for line, walker, col in zip(ax.lines, (5, 8), (2, 0), strict=True):
                np.testing.assert_array_equal(line.get_xdata(), selection.steps)
                np.testing.assert_array_equal(line.get_ydata(), selection.chain[:, col, slot])
                self.assertEqual(line.get_label(), f"Walker {walker}")
        with self.assertRaisesRegex(ValueError, "walker IDs"):
            plot_traces(selection, walkers=[0])
        with self.assertRaisesRegex(ValueError, "distinct canonical"):
            plot_traces(selection, ["p_0", "p_0"])

        # Execute the notebook's display function in isolation. Closing the
        # displayed figure deregisters it from the inline backend's pending
        # figures while retaining the same object for named export.
        notebook = Path(__file__).resolve().parents[2] / "examples/configured_emcee/analyze_photometry.ipynb"
        cells = json.loads(notebook.read_text())["cells"]
        functions = [node for cell in cells if cell["cell_type"] == "code"
                     for node in ast.parse("".join(cell["source"])).body
                     if isinstance(node, ast.FunctionDef) and node.name == "show_figure"]
        self.assertEqual(len(functions), 1)
        namespace = {"plt": plt, "display": Mock(), "figures": {}}
        exec(compile(ast.Module(body=functions, type_ignores=[]), str(notebook), "exec"), namespace)
        namespace["show_figure"]("trace", fig)
        namespace["display"].assert_called_once_with(fig)
        self.assertFalse(plt.fignum_exists(fig.number))
        self.assertIs(namespace["figures"]["trace"], fig)

    def test_corner_and_optional_dependencies(self) -> None:
        """Pass every ordered row to corner and expose unavailable dependency and data."""
        import corner
        selection = _selection(np.random.default_rng(42).normal(size=(20, 3, 2)))
        with patch.object(corner, "corner", wraps=corner.corner) as called:
            fig, axes = plot_corner(selection, ["p_1", "p_0"], bins=5, plot_contours=False)
        self.assertEqual(axes.shape, (2, 2))
        self.assertIs(axes[0, 0].figure, fig)
        np.testing.assert_array_equal(called.call_args.args[0], selection.get_chain(flat=True)[:, [1, 0]])
        self.assertEqual(called.call_args.kwargs["labels"], ["p_1 [unit]", "p_0 [unit]"])
        for values, message in ((np.zeros((1, 1, 2)), "Insufficient"), (np.ones((4, 2, 2)), "Degenerate")):
            with self.assertWarnsRegex(UserWarning, message):
                _, failure = plot_corner(_selection(values))
            self.assertIn(message, failure[0].texts[0].get_text())
        with self.assertWarnsRegex(UserWarning, "Degenerate or insufficient"):
            plot_marginals(_selection(np.ones((4, 2, 1))))
        with patch.dict(sys.modules, {"corner": None}):
            with self.assertRaises(ImportError):
                plot_corner(selection)
        subprocess.run([sys.executable, "-c", "import sys; sys.modules['matplotlib']=None; "
                        "sys.modules['corner']=None; import lisa.analysis.plotting"], check=True)

    def test_history(self) -> None:
        """Use actual retained prefix endpoints, length qualification and intervals."""
        selection = _mixed_selection()
        history = selection.diagnostic_history(stops=(14, 688, 2040), credible_levels=(.68,))
        fig, axes = plot_convergence(history, ["slow", "white"])
        self.assertEqual(axes.shape, (2, 3))
        steps = [prefix.last_step for prefix in history.prefixes]
        for panels, slot in zip(axes, (1, 0), strict=True):
            tau, ratio, marginal = panels
            rows = [prefix.report.parameters[slot] for prefix in history.prefixes]
            for axis, field in ((tau, "tau_original"), (ratio, "n_over_tau")):
                self.assertIs(axis.figure, fig)
                np.testing.assert_array_equal(axis.lines[0].get_xdata(), steps)
                values = np.array([getattr(row, field) for row in rows], dtype=float)
                np.testing.assert_array_equal(axis.lines[0].get_ydata(), values)
                for index, qualified in enumerate((True, False)):
                    expected = [[step, value] for step, value, row in zip(steps, values, rows)
                                if np.isfinite(value) and row.qualified == qualified]
                    np.testing.assert_array_equal(axis.collections[index].get_offsets(), np.array(expected).reshape(-1, 2))
                np.testing.assert_array_equal(axis.collections[2].get_offsets()[:, 0], np.array(steps)[~np.isfinite(values)])
            np.testing.assert_array_equal(ratio.lines[1].get_ydata(), [history.tol]*2)
            np.testing.assert_array_equal(marginal.lines[0].get_xdata(), steps)
            np.testing.assert_array_equal(marginal.lines[0].get_ydata(), [p.medians[slot] for p in history.prefixes])
            expected = [[[step, low], [step, high]] for step, p in zip(steps, history.prefixes)
                        for low, high in p.credible_intervals[slot][0].regions]
            np.testing.assert_array_equal(marginal.collections[0].get_segments(), expected)

        # With no finite estimates at any endpoint, unavailable markers must
        # still lie inside the visible original-step axis limits.
        constant = _selection(np.ones((4, 3, 1)), start=20, thin=3)
        unavailable = constant.diagnostic_history(every=2)
        _, panels = plot_convergence(unavailable)
        for axis in panels[0, :2]:
            left, right = axis.get_xlim()
            xs = axis.collections[2].get_offsets()[:, 0]
            np.testing.assert_array_equal(xs, [p.last_step for p in unavailable.prefixes])
            self.assertTrue(np.all((left < xs) & (xs < right)))


class ScientificPlots(unittest.TestCase):
    """Compare plots to actual retained reconstruction without refitting."""

    def tearDown(self) -> None:
        plt.close("all")

    def test_reconstruction_and_prior_artists(self) -> None:
        """Check native observation, joint training, knot and model-band arrays."""
        with TemporaryDirectory() as output, spline_fixture() as (config, _):
            engine = Posterior.from_config(config, backend="configured")
            theta = _pack(engine, named_point())
            saved = explore(posterior=engine, output_folder=output, run_name="spline", n_steps=2, seed=7,
                            initialization_overrides=_spline_overrides(engine.layout.names, theta))
            run = open_run(saved.run)
            first = run.spec.datasets[0].name
            result = run.predict(theta, datasets=[first], include_splines=True)
            visit = result.visit(first)
            _, native = inputs(run.spec)
            selection = run.get_posterior()
            prior = run.posterior_model.prior.sample(np.random.default_rng(27), 150)
            np.testing.assert_array_equal(prior, run.posterior_model.prior.sample(np.random.default_rng(27), 150))
            slot = len(selection.parameters)-1
            name = selection.parameters[slot].name
            _, ax = plot_marginals(selection, [name], prior_draws=prior, bins=10)
            posterior = selection.get_chain(flat=True)[:, slot]
            edges = np.histogram_bin_edges(np.r_[prior[:, slot], posterior], bins=10)
            for path, values in zip(ax[0].patches, (prior[:, slot], posterior), strict=True):
                density, _ = np.histogram(values, bins=edges, density=True)
                np.testing.assert_array_equal(path.get_xy()[1:-1:2, 0][:10], edges[:-1])
                np.testing.assert_allclose(path.get_xy()[1:-1:2, 1][:10], density)
            with patch.object(OrderedSpline, "fit", side_effect=AssertionError("plot refit")):
                order = np.argsort(visit.time, kind="stable")
                for frame, data, model, errors in (
                    ("observed", visit.observation, visit.model.mean, visit.model.effective_error),
                    ("instrument_corrected", visit.instrument_corrected_observation, visit.model.diluted_model, visit.model.effective_error),
                    ("astrophysical", visit.astrophysical_observation, visit.model.astrophysical, visit.astrophysical_effective_error),
                    ("residual", visit.model.residual, np.zeros_like(visit.time), visit.model.effective_error),
                ):
                    fig, axis = plot_observed(visit, frame=frame, uncertainty="effective")
                    self.assertIs(axis.figure, fig)
                    np.testing.assert_array_equal(axis.lines[0].get_xdata(), visit.time)
                    np.testing.assert_array_equal(axis.lines[0].get_ydata(), data)
                    np.testing.assert_array_equal(axis.lines[1].get_ydata(), model[order])
                    segments = np.asarray(axis.collections[0].get_segments())
                    np.testing.assert_array_equal(segments[:, :, 1], np.column_stack((data-errors, data+errors)))
                shared = False
                for stage in result.splines:
                    members = [m.dataset for m in stage.definition.matches]
                    if first not in members:
                        continue
                    j = members.index(first)
                    correction = stage.corrections[j]
                    start = sum(len(c) for c in stage.corrections[:j])
                    before = stage.residuals[start:start+len(correction)]
                    coordinates = tuple(native[key] for key in stage.definition.matches[j].indicators)
                    fig, panels = plot_spline(stage, visit, run.observations)
                    self.assertEqual(len(panels), 6)
                    self.assertIn(f"{len(members)} member(s)", panels[2].get_title())
                    raw_knots = stage.fitted._spline.get_knots()
                    if len(coordinates) == 1:
                        raw_knots = (raw_knots,)
                        np.testing.assert_array_equal(panels[3].collections[0].get_offsets(), np.column_stack((coordinates[0], correction*1e6)))
                        np.testing.assert_array_equal(panels[2].collections[0].get_offsets(), np.column_stack((stage.fitted.coordinates[0], stage.centered_residuals*1e6)))
                        np.testing.assert_array_equal([line.get_xdata()[0] for line in panels[2].lines[1:]], np.unique(raw_knots[0]))
                    else:
                        shared = shared or len(members) > 1
                        np.testing.assert_array_equal(panels[3].collections[0].get_offsets(), np.column_stack(coordinates))
                        np.testing.assert_array_equal(panels[3].collections[0].get_array(), correction*1e6)
                        np.testing.assert_array_equal(panels[2].collections[0].get_offsets(), np.column_stack(stage.fitted.coordinates))
                        np.testing.assert_array_equal(panels[2].collections[0].get_array(), stage.centered_residuals*1e6)
                        n_x = len(np.unique(raw_knots[0]))
                        np.testing.assert_array_equal([line.get_xdata()[0] for line in panels[2].lines[:n_x]],
                                                      np.unique(raw_knots[0]))
                        np.testing.assert_array_equal([line.get_ydata()[0] for line in panels[2].lines[n_x:]],
                                                      np.unique(raw_knots[1]))
                    for actual, expected in zip(stage.fitted.knots, raw_knots, strict=True):
                        np.testing.assert_array_equal(actual, expected)
                        self.assertFalse(actual.flags.writeable)
                    np.testing.assert_array_equal(panels[4].collections[0].get_offsets(), np.column_stack((visit.time, before*1e6)))
                    np.testing.assert_array_equal(panels[4].collections[1].get_offsets(), np.column_stack((visit.time, (before-correction)*1e6)))
                    np.testing.assert_array_equal(panels[5].collections[1].get_offsets(), np.column_stack((visit.time, visit.model.cumulative_spline*1e6)))
                self.assertTrue(shared)
            times = visit.time[::-1]
            grid = run.predict_astrophysical(theta, dataset=first, time=times)
            identity = grid.transits[0].identity
            phase = grid.phases[0]
            key = ("phase_intrinsic", phase.definition.star, phase.definition.planet, phase.definition.model)
            fig, ax = plot_astrophysical(grid, ["astrophysical", ("transit", identity.star, identity.planet, identity.model), key], period=2., epoch=times[0])
            folded = ((times-times[0])/2.+.5)%1-.5
            order = np.argsort(folded, kind="stable")
            for line, array in zip(ax.lines, (grid.total, grid.transits[0].flux, phase.intrinsic), strict=True):
                np.testing.assert_array_equal(line.get_xdata(), folded[order])
                np.testing.assert_array_equal(line.get_ydata(), array[order])
            batch = run.predict_astrophysical(selection.draw_samples(4, seed=4), dataset=first, time=times,
                                              components=["astrophysical"])
            summary = batch.summary("astrophysical", credible_levels=(.68,))
            _, ax = plot_prediction_band(batch, credible_levels=(.68,))
            order = np.argsort(times)
            np.testing.assert_array_equal(ax.lines[0].get_ydata(), summary.mean[order])
            vertices = ax.collections[0].get_paths()[0].vertices
            lower, upper = summary.credible_bands[.68]
            for x, lo, hi in zip(times, lower, upper, strict=True):
                np.testing.assert_array_equal([vertices[vertices[:, 0] == x, 1].min(), vertices[vertices[:, 0] == x, 1].max()], [lo, hi])
