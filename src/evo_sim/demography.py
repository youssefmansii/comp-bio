import math

import demes


def generation_time(time):
    """Round a Demes time to the nearest census, with halves rounded up."""
    if math.isinf(time):
        return time
    return math.floor(time + 0.5)


class Demography:
    def __init__(self, graph):
        self.graph = graph.in_generations()
        self.end = min(generation_time(deme.end_time) for deme in self.graph.demes)
        boundaries = [self.end]

        for deme in self.graph.demes:
            for epoch in deme.epochs:
                start = generation_time(epoch.start_time)
                end = generation_time(epoch.end_time)
                if start <= end:
                    raise ValueError(f"An epoch of {deme.name} vanishes after rounding times.")
                if epoch.size_function not in {"constant", "exponential"}:
                    raise ValueError(f"Unsupported size function: {epoch.size_function}.")
                if epoch.selfing_rate or epoch.cloning_rate:
                    raise ValueError("This model requires zero selfing and cloning rates.")
                boundaries.append(end)
                if math.isfinite(start):
                    boundaries.append(start)

        self.migrations = []
        for migration in self.graph.migrations:
            start = generation_time(migration.start_time)
            end = generation_time(migration.end_time)
            if start <= end:
                raise ValueError("A migration interval vanishes after rounding times.")
            self.migrations.append((start, end, migration))
            if math.isfinite(start):
                boundaries.append(start)
            boundaries.append(end)

        self.pulses = {}
        for pulse in self.graph.pulses:
            time = generation_time(pulse.time)
            parents, children = self.sizes_at(time), self.sizes_at(time - 1)
            if pulse.dest not in children or any(source not in parents for source in pulse.sources):
                raise ValueError("A pulse has no source or destination at its rounded census.")
            self.pulses.setdefault(time, []).append(pulse)
            boundaries.append(time)

        oldest = max(boundaries)
        self.default_start = oldest + 1 if oldest > self.end else self.end + 100

    @classmethod
    def load(cls, filename):
        return cls(demes.load(filename))

    def sizes_at(self, time):
        """Return sizes at a census before events on that boundary."""
        sizes = {}
        for deme in self.graph.demes:
            for epoch in deme.epochs:
                start = generation_time(epoch.start_time)
                end = generation_time(epoch.end_time)
                if end <= time < start:
                    size = epoch.start_size
                    if epoch.size_function == "exponential":
                        fraction = (start - time) / (start - end)
                        log_size = (1 - fraction) * math.log(epoch.start_size)
                        log_size += fraction * math.log(epoch.end_size)
                        size = math.exp(log_size)
                    sizes[deme.name] = max(1, math.floor(size + 0.5))
                    break
        return sizes

    def parent_weights(self, time, parents, children):
        """Map each child to a mixture of parental demes (None means wild type)."""
        weights = {}
        for deme in self.graph.demes:
            name = deme.name
            if name not in children:
                continue
            if name in parents:
                weights[name] = {name: 1.0}
            elif deme.ancestors:
                weights[name] = dict(zip(deme.ancestors, deme.proportions))
            else:
                weights[name] = {None: 1.0}

        incoming = {}
        for start, end, migration in self.migrations:
            if end <= time < start and migration.dest in children:
                incoming.setdefault(migration.dest, {})[migration.source] = migration.rate
        for dest, rates in incoming.items():
            remaining = max(0.0, 1 - sum(rates.values()))
            weights[dest] = {dest: remaining, **rates}

        # Pulse sources refer to the parent census, including for simultaneous pulses.
        for pulse in self.pulses.get(time, []):
            remaining = max(0.0, 1 - sum(pulse.proportions))
            mixture = {source: value * remaining for source, value in weights[pulse.dest].items()}
            for source, proportion in zip(pulse.sources, pulse.proportions):
                mixture[source] = mixture.get(source, 0) + proportion
            weights[pulse.dest] = mixture

        return weights
