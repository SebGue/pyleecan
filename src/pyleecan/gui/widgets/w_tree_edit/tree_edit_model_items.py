"""Items of the TreeEditModel: Pyleecan objects and unknown values."""

class ObjectItem:
    """TreeEditModel item class."""

    def __init__(self, obj, name, index=None, parent=None):
        self._parent = parent
        self._obj = obj
        self._name = name
        self._index = index
        self._children = []

        self._columns = 1

        if parent is not None:
            parent.appendChild(self)

    def parent(self):
        """Parent of the item."""
        return self._parent

    def children(self):
        """Children of the item."""
        return self._children

    def child(self, row):
        """Child of a row (None without it)."""
        if row >= self.childCount():
            return None
        return self._children[row]

    def childCount(self):
        """Number of children."""
        return len(self._children)

    def row(self):
        """Row of the item in its parent."""
        if self._parent is not None:
            children = self._parent.children()
            return children.index(self) if self in children else None

    def columnCount(self):
        """Number of columns."""
        return self._columns

    def object(self):
        """Object of the item."""
        return self._obj

    def name(self):
        """Name of the item."""
        return self._name

    def appendChild(self, item):
        """Add a child."""
        self._children.append(item)
        item._parent = self

    def clearChildren(self):
        """Remove the children."""
        self._children = []

    def setObject(self, obj):
        """Replace the object of the item."""
        self._obj = obj

    def data(self, role=None):
        """Data of the item (none)."""
        return None

    def index(self):
        """Index of the item in the model."""
        return self._index


class UnknownItem(ObjectItem):
    """Convienence class for unknown (not implemented yet) objects."""

    pass
