"""Custom exception types for user-fixable input and I/O errors."""


class InputError(Exception):
    """Raised when user-supplied inputs or writable outputs cannot be processed."""
