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
