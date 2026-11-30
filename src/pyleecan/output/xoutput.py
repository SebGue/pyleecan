    def append(self, elem):
        """Method to behave like a list and access quickly to output_list"""
        return self.output_list.append(elem)
    def count(self, x):
        """
        Return the number of times x appears in the list.
        """

        return self.output_list.count(x)
