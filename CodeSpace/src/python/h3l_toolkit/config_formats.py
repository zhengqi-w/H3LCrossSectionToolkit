"""Strict JSON-compatible input values for JSON and YAML configuration files."""

from __future__ import annotations

import json
import math
from pathlib import Path
import re


class ConfigError(ValueError):
    pass


def _json_object(pairs):
    result = {}
    for key, value in pairs:
        if key in result:
            raise ConfigError(f"duplicate configuration key {key!r}")
        result[key] = value
    return result


def _yaml_load(raw: bytes):
    try:
        import yaml
    except ImportError as exc:
        raise ConfigError("YAML requires PyYAML; install the toolkit dependencies") from exc

    class Loader(yaml.SafeLoader):
        pass

    Loader.yaml_implicit_resolvers = {
        key: [(tag, pattern) for tag, pattern in values if tag not in {
            'tag:yaml.org,2002:bool', 'tag:yaml.org,2002:float',
            'tag:yaml.org,2002:int', 'tag:yaml.org,2002:timestamp'}]
        for key, values in Loader.yaml_implicit_resolvers.items()
    }
    Loader.add_implicit_resolver('tag:yaml.org,2002:bool',
                                re.compile(r'^(?:true|false)$', re.IGNORECASE), list('tTfF'))
    Loader.add_implicit_resolver('tag:yaml.org,2002:int',
                                re.compile(r'^[-+]?(?:0|[1-9][0-9]*)$'), list('-+0123456789'))
    Loader.add_implicit_resolver('tag:yaml.org,2002:float', re.compile(
        r'^[-+]?(?:(?:[0-9]+\.[0-9]*|\.[0-9]+)(?:[eE][-+]?[0-9]+)?|'
        r'[0-9]+[eE][-+]?[0-9]+|\.(?:inf|Inf|INF|nan|NaN|NAN))$'),
        list('-+0123456789.'))

    def mapping(loader, node, deep=False):
        result = {}
        for key_node, value_node in node.value:
            if key_node.tag == 'tag:yaml.org,2002:merge':
                raise ConfigError("YAML << merges are unsupported; use include or named presets")
            key = loader.construct_object(key_node, deep=deep)
            if not isinstance(key, str):
                raise ConfigError(f"YAML mapping keys must be strings at line {key_node.start_mark.line + 1}")
            if key in result:
                raise ConfigError(f"duplicate configuration key {key!r} at line {key_node.start_mark.line + 1}")
            result[key] = loader.construct_object(value_node, deep=deep)
        return result

    Loader.add_constructor('tag:yaml.org,2002:map', mapping)
    try:
        return yaml.load(raw, Loader=Loader)
    except yaml.YAMLError as exc:
        raise ConfigError(str(exc)) from exc


def _validate(value, active=None, budget=None, depth=0):
    active = set() if active is None else active
    budget = [100000] if budget is None else budget
    budget[0] -= 1
    if budget[0] < 0 or depth > 64:
        raise ConfigError("configuration nesting/alias expansion limit exceeded")
    if isinstance(value, (dict, list)):
        identity = id(value)
        if identity in active:
            raise ConfigError("cyclic YAML aliases are unsupported")
        active.add(identity)
        children = value.values() if isinstance(value, dict) else value
        if isinstance(value, dict) and any(not isinstance(key, str) for key in value):
            raise ConfigError("configuration mapping keys must be strings")
        for child in children:
            _validate(child, active, budget, depth + 1)
        active.remove(identity)
    elif isinstance(value, float) and not math.isfinite(value):
        raise ConfigError("non-finite configuration value")
    elif value is not None and not isinstance(value, (str, bool, int, float)):
        raise ConfigError(f"unsupported configuration value type {type(value).__name__}")


def load_document(source: Path, raw: bytes) -> dict:
    try:
        if source.suffix.lower() in {'.yaml', '.yml'}:
            value = _yaml_load(raw)
        else:
            value = json.loads(raw, object_pairs_hook=_json_object,
                               parse_constant=lambda token: (_ for _ in ()).throw(
                                   ConfigError(f"non-finite JSON value {token}")))
        _validate(value)
        if not isinstance(value, dict):
            raise ConfigError("configuration must be an object")
        return value
    except (ValueError, RecursionError) as exc:
        raise ConfigError(f"cannot load config {source}: {exc}") from exc
