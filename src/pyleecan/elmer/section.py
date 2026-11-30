    # -*- coding: utf-8 -*-


    def __missing__(self, key):
        """method to implement self[key] for dict subclasses when key is not in the dict."""
        return self._statements.__missing__(key)
    # -*- coding: utf-8 -*-


    def __reversed__(self):
        """Built-in to implement reverse iteration"""
        return self._statements.__reversed__()
    # -*- coding: utf-8 -*-


    def __setitem__(self, key, value):
        """Called to implement assignment to self[key]."""
        if isinstance(value, tuple):
            self._statements.__setitem__(key, value[0])
            if len(tuple) >= 1:
                self._comments.__setitem__(key, value[1])
            else:
                self._comments.__setitem__(key, None)
        else:
            self._statements.__setitem__(key, value)
            self._comments.__setitem__(key, None)
    # -*- coding: utf-8 -*-


    def keys(self):
        """Return keys to behave like a dict"""
        return self._statements.keys()
