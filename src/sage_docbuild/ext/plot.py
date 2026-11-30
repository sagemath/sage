"""Keep Sage symbolic assumptions local to independent documentation plots."""

from matplotlib.sphinxext.plot_directive import PlotDirective


class SagePlotDirective(PlotDirective):
    """Run an independent plot with fresh symbolic assumptions."""

    def run(self):
        if 'context' in self.options:
            return super().run()

        from sage.symbolic.assumptions import assuming

        # Matplotlib uses a fresh namespace here, but Sage's assumptions are
        # process-wide. Restore them even if the independent plot fails.
        with assuming(replace=True):
            return super().run()


def setup(app):
    app.setup_extension('matplotlib.sphinxext.plot_directive')
    app.add_directive('plot', SagePlotDirective, override=True)
    return {'parallel_read_safe': True, 'parallel_write_safe': True}
