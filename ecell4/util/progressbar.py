from __future__ import annotations
import sys
import collections.abc

from ._typing import Observers, Simulator

try:
    from IPython.display import clear_output
    have_ipython = True
except ImportError:
    have_ipython = False

class ProgressBar:

    def __init__(self, width: int = 30, slug: str = '#', space: str = '-',
                 bar_template: str = ' [{bar}]  {info}', head: str | None = None) -> None:
        self.width = width
        self.slug = slug
        self.space = space
        self.bar_template = bar_template
        self.head = head

        # self.markers = '|/-\\'
        # self.__updates = 0

        self.__last = (0.0, 0.0)

        self.update(0.0)

        if have_ipython:
            self.animate = self.animate_ipython
            self.flush = self.flush_ipython
        else:
            self.animate = self.animate_noipython
            self.flush = self.flush_noipython

    def format_eta(self, eta: float) -> str:
        eta = int(eta)
        seconds = eta % 60
        eta //= 60
        minutes = eta % 60
        eta //= 60
        hours = eta % 24
        eta //= 24
        if eta > 0:
            days = eta
            return '{:d} {:02d}:{:02d}:{:02d}'.format(days, hours, minutes, seconds)
        else:
            return '{:02d}:{:02d}:{:02d}'.format(hours, minutes, seconds)

    def update(self, progress: float, elapsed: float | None = None) -> None:
        if progress > 1.0:
            progress = 1.0
        elif progress < 0.0:
            progress = 0.0

        nmax = self.width - 2
        n = int(round(progress * nmax))

        if self.head is not None and (0 < n < nmax):
            bar = '{}{}{}'.format(self.slug * (n - 1), self.head, self.space * (nmax - n))
        else:
            bar = '{}{}'.format(self.slug * n, self.space * (nmax - n))

        # marker += '  {}'.format(self.markers[self.__updates])
        # self.__updates = (self.__updates + 1) % len(self.markers)

        info = '  {:>5.1f}%'.format(progress * 100)
        if elapsed is not None:
            info += '  Elapsed:  ' + self.format_eta(elapsed)
            # info += '  Elapsed:  ' + "{}".format(elapsed)
            if progress > self.__last[0]:
                # speed = elapsed / progress
                speed = (elapsed - self.__last[1]) / (progress - self.__last[0])
                info += ' ETA:  ' + self.format_eta(speed * (1.0 - progress))
                # info += ' ETA:  ' + "{}".format(speed * (1.0 - progress))
            self.__last = (progress, elapsed)

        items = {'bar': bar, 'info': info}
        self.progressbar = self.bar_template.format(**items)

    def flush_ipython(self) -> None:
        try:
            clear_output()
        except Exception:
            # terminal IPython has no clear_output
            pass
        print('\r', end='')
        sys.stdout.flush()

    def flush_noipython(self) -> None:
        print('\r', end='')
        sys.stdout.flush()

    def animate_ipython(self, progress: float, elapsed: float | None = None) -> None:
        self.update(progress, elapsed)

        try:
            clear_output()
        except Exception:
            # terminal IPython has no clear_output
            pass
        print('\r {}'.format(self.progressbar), end='')
        sys.stdout.flush()

    def animate_noipython(self, progress: float, elapsed: float | None = None) -> None:
        self.update(progress, elapsed)
        print('\r{}'.format(self.progressbar), end='')
        sys.stdout.flush()

class ProgressBarSimulatorWrapper:
    """A wrapper class to show a progress bar for running a simulation
    """

    def __init__(self, sim: Simulator, timeout: float = 10, flush: bool = False, **kwargs) -> None:
        """Constructor.

        Parameters
        ----------
        sim : Simulator
            A wrapped Simulator object
        timeout : float, optional
            An interval to update the progress bar. Given as seconds.
            Default is 10.
        flush : bool, optional
            Clear the output at finishing a simulation.
            Default is False.

        See Also
        --------
        ProgressBar

        """
        if int(timeout) <= 0:
            raise ValueError(
                'timeout [{}] must be larger than 0.'.format(timeout))
        self.__sim = sim
        self.__timeout = timeout
        self.__flush = flush
        self.__kwargs = kwargs

    def run(self, duration: float, obs: Observers) -> None:
        """Run the simulation.

        Parameters
        ----------
        duration : Real
            a duration for running a simulation.
                A simulation is expected to be stopped at t() + duration.
        observers : list of Obeservers, optional
            observers

        """
        from ecell4_base.core import TimeoutObserver

        timeout = TimeoutObserver(self.__timeout)
        if isinstance(obs, collections.abc.Iterable):
            obs = tuple(obs) + (timeout, )
        else:
            obs = (obs, timeout)
        p = ProgressBar(**self.__kwargs)
        p.animate(0.0)
        tstart = self.__sim.t()
        upto = tstart + duration
        while self.__sim.t() < upto:
            self.__sim.run(upto - self.__sim.t(), obs)
            p.animate((self.__sim.t() - tstart) / duration, timeout.accumulation())
        if self.__flush:
            p.flush()
        else:
            print()

    def __getattr__(self, key: str):
        return getattr(self.__sim, key)

progressbar = ProgressBarSimulatorWrapper

class ProgressBarNotebook:
    """A wrapper class to show a progress bar for running a simulation
    """

    def __init__(self, sim: Simulator, timeout: float = 10, wait: float = 0.3, **kwargs) -> None:
        """Constructor.

        Parameters
        ----------
        sim : Simulator
            A wrapped Simulator object
        timeout : float, optional
            An interval to update the progress bar. Given as seconds.
            Default is 10.
        wait : float, optional
            A waiting time for refleshing the progress bar.
            Given as seconds. Default is 0.3.

        """
        if int(timeout) <= 0:
            raise ValueError(
                'timeout [{}] must be larger than 1.'.format(timeout))
        elif wait < 0:
            raise ValueError('wait [{}] must be non-negative'.format(wait))

        self.__sim = sim
        self.__timeout = timeout
        self.__wait = wait
        self.__kwargs = kwargs

        self.__last = (0.0, 0.0)

    @staticmethod
    def format_eta(eta: float) -> str:
        eta = int(eta)
        seconds = eta % 60
        eta //= 60
        minutes = eta % 60
        eta //= 60
        hours = eta % 24
        eta //= 24
        if eta > 0:
            days = eta
            return '{:d} {:02d}:{:02d}:{:02d}'.format(days, hours, minutes, seconds)
        else:
            return '{:02d}:{:02d}:{:02d}'.format(hours, minutes, seconds)

    def get_text(self, progress: float, elapsed: float | None) -> str:
        info = '  {:>5.1f}%'.format(progress * 100)
        if elapsed is not None:
            info += '  Elapsed:  ' + self.format_eta(elapsed)
            # info += '  Elapsed:  ' + "{}".format(elapsed)
            if progress > self.__last[0]:
                # speed = elapsed / progress
                speed = (elapsed - self.__last[1]) / (progress - self.__last[0])
                info += ' ETA:  ' + self.format_eta(speed * (1.0 - progress))
                # info += ' ETA:  ' + "{}".format(speed * (1.0 - progress))
            self.__last = (progress, elapsed)
        return info

    def run(self, duration: float, obs: Observers | None = None) -> None:
        """Run the simulation.

        Parameters
        ----------
        duration : Real
            a duration for running a simulation.
                A simulation is expected to be stopped at t() + duration.
        obs : list of Obeservers, optional
            observers

        """
        from ecell4_base.core import TimeoutObserver

        timeout = TimeoutObserver(self.__timeout)
        if obs is None:
            obs = (timeout, )
        elif isinstance(obs, collections.abc.Iterable):
            obs = tuple(obs) + (timeout, )
        else:
            obs = (obs, timeout)

        from ipywidgets import FloatProgress, HBox, HTML
        from IPython.display import display
        from time import sleep

        fp = FloatProgress(min=0, max=100)
        ptext = HTML()
        display(HBox(children=[fp, ptext]))

        tstart = self.__sim.t()
        upto = tstart + duration
        while self.__sim.t() < upto:
            self.__sim.run(upto - self.__sim.t(), obs)
            value = (self.__sim.t() - tstart) / duration
            fp.value = value * 100
            ptext.value = self.get_text(value, timeout.accumulation())
            sleep(self.__wait)

        fp.value = 100
        ptext.value = self.get_text(1, timeout.accumulation())

    def __getattr__(self, key: str):
        return getattr(self.__sim, key)

progressbar_notebook = ProgressBarNotebook


if __name__ == "__main__":
    import time

    # print(have_ipython)

    p = ProgressBar()
    for i in range(1001):
        p.animate(i * 0.001, i * 0.03)
        time.sleep(0.03)
    print()
