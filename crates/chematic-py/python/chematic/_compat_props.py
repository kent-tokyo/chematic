"""Per-atom and per-bond properties with RDKit's ``SetProp``/``GetProp`` rules.

Values live on the owning ``Mol``. Names starting with ``_`` that the caller did
not set are RDKit's computed properties (``_CIPCode`` and the like): chematic
does not compute them, so asking for one raises instead of answering "absent".
"""

from __future__ import annotations

_UNSET = object()


class Properties:
    """Mixin for the ``Atom`` and ``Bond`` wrappers."""

    __slots__ = ()

    def _props(self) -> dict:
        raise NotImplementedError

    def _builtin_props(self) -> dict:
        return {}

    def _lookup(self, key: str):
        props = self._props()
        if key in props:
            return props[key]
        builtin = self._builtin_props()
        if key in builtin:
            return builtin[key]
        if key.startswith("_"):
            raise NotImplementedError(f"RDKit's computed property {key!r} is not available")
        raise KeyError(key)

    def HasProp(self, key: str) -> int:
        try:
            self._lookup(key)
        except KeyError:
            return 0
        return 1

    def ClearProp(self, key: str) -> None:
        self._props().pop(key, None)

    def SetProp(self, key: str, val) -> None:
        self._props()[key] = str(val)

    def SetIntProp(self, key: str, val: int) -> None:
        self._props()[key] = int(val)

    def SetUnsignedProp(self, key: str, val: int) -> None:
        if val < 0:
            raise OverflowError("can't convert negative value to unsigned int")
        self._props()[key] = int(val)

    def SetDoubleProp(self, key: str, val: float) -> None:
        self._props()[key] = float(val)

    def SetBoolProp(self, key: str, val: bool) -> None:
        self._props()[key] = bool(val)

    def GetProp(self, key: str) -> str:
        value = self._lookup(key)
        if isinstance(value, bool):
            return "1" if value else "0"
        if isinstance(value, float):
            return repr(value)
        return str(value)

    def GetIntProp(self, key: str) -> int:
        return int(self._lookup(key))

    def GetUnsignedProp(self, key: str) -> int:
        value = int(self._lookup(key))
        if value < 0:
            raise OverflowError("property is negative")
        return value

    def GetDoubleProp(self, key: str) -> float:
        return float(self._lookup(key))

    def GetBoolProp(self, key: str) -> bool:
        value = self._lookup(key)
        if isinstance(value, str):
            if value not in ("0", "1", "true", "false", "True", "False"):
                raise ValueError(f"property {key!r} is not a bool")
            return value in ("1", "true", "True")
        return bool(value)

    def GetPropNames(self, includePrivate: bool = False, includeComputed: bool = False) -> list:
        if includeComputed:
            raise NotImplementedError("computed properties are not available")
        names = list(self._builtin_props())
        names += [k for k in self._props() if k not in names]
        return [k for k in names if includePrivate or not k.startswith("_")]

    def GetPropsAsDict(self, includePrivate: bool = False, includeComputed: bool = False) -> dict:
        if includeComputed:
            raise NotImplementedError("computed properties are not available")
        merged = {**self._builtin_props(), **self._props()}
        return {k: v for k, v in merged.items() if includePrivate or not k.startswith("_")}
