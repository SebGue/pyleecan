    # -*- coding: utf-8 -*-


    def __missing__(self, key):
        """method to implement self[key] for dict subclasses when key is not in the dict."""
        return self._statements.__missing__(key)
    # -*- coding: utf-8 -*-


    def __reversed__(self):
        """Built-in to implement reverse iteration"""
        return self._statements.__reversed__()
