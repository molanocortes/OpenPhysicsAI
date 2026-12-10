"""openphysicsai: drive OpenPhysicsAI from Python (docs/python.md).

    import sys; sys.path.insert(0, "/path/to/OpenPhysicsAI/python")    # or: pip install -e /path/to/OpenPhysicsAI/python
    from openphysicsai import Client, ToolError
    from openphysicsai.readers import read_npz

Client (a typed MCP client of openphysics-mcp: spawn, command, http), Result, Image and the errors (ToolError,
JobFailed, ProtocolError, ServerExited, CallTimeout) are here; the result readers are in openphysicsai.readers, the raw
JSON-RPC sessions (StdioSession, the client tools/mcptest.py tests the server with, and HttpSession) in
openphysicsai.session. The Python standard library is enough; NumPy is used by the readers when it is there.
"""
from .client import (CallTimeout, Client, Image, JobFailed, OpenPhysicsError, ProtocolError, Result, ServerExited,
                     ToolError, find_server)
from .session import HttpSession, StdioSession

__version__ = "0.1.0.dev0"
__all__ = ["Client", "Result", "Image", "OpenPhysicsError", "ToolError", "JobFailed", "ProtocolError", "ServerExited",
           "CallTimeout", "StdioSession", "HttpSession", "find_server", "__version__"]
