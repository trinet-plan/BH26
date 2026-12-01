"""Normalized local evidence contracts used by offline runs and provider tests."""


class LocalPopulationProvider:
    def __init__(self, name, observations):
        self.name = name
        self.observations = observations

    def get_frequency(self, variant, context=None):
        matches = [item for item in self.observations if item.get("variant_key") == variant.key]
        return matches or None
