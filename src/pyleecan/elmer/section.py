    # -*- coding: utf-8 -*-
    def __delitem__(self, key):
        """Called to implement deletion of self[key]."""
        self._statements.__delitem__(key)
        self._comments.__delitem__(key)
    # -*- coding: utf-8 -*-


    def __getitem__(self, idx):
        """Method to behave like a dict and get the value (and comment as a tuple)"""
        value = self._statements.__getitem__(idx)
        comment = self._comments.__getitem__(idx)
        return (value, comment)
    # -*- coding: utf-8 -*-


    def __iter__(self):
        """Method to behave like a dict and iterate the keys"""
        return self._statements.__iter__()
    # -*- coding: utf-8 -*-


    def __len__(self):
        """Method to behave like a dict and the number of keys"""
        return self._statements.__len__()
