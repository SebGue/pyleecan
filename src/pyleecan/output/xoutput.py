    def __delitem__(self, key):
        """Called to implement deletion of self[key]."""
        return self.xoutput_dict.__delitem__(key)
    def __getitem__(self, idx):
        """Method to behave like a list or a dict and iterate in the object"""
        if isinstance(idx, int) or isinstance(idx, slice):
            return self.output_list.__getitem__(idx)
        else:
            return self.xoutput_dict.__getitem__(idx)
    def __iter__(self):
        """Method to behave like a list and iterate in the object"""
        return iter(self.output_list)
    def __len__(self):
        """Method to behave like a list and iterate in the object"""
        if self.nb_simu != None:
            return self.nb_simu
        else:
            return len(self.output_list)
    def __missing__(self, key):
        """
        Called by XOutput.__getitem__() to implement self[key]
        for dict subclasses when key is not in the dictionary.
        """
        return self.xoutput_dict.__missing__(key)
    def __next__(self):
        """Method to behave like a list and iterate in the object"""
        return next(self.output_list)
    def __reversed__(self):
        """Built-in to implement reverse iteration"""
        return reversed(self.output_list)
    def __setitem__(self, key, value):
        """Called to implement assignment to self[key]."""
        if isinstance(key, int) or isinstance(key, slice):
            return self.output_list.__setitem__(key, value)
        else:
            return self.xoutput_dict.__setitem__(key, value)
