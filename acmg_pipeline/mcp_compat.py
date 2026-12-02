"""The mcp streamable-HTTP client, under whichever name the installed mcp version exports.

Newer mcp releases name it streamable_http_client; older ones streamablehttp_client (no
underscore). An ImportError on the newer name was observed in a user's environment, so
both spellings are supported. The pipeline's PubMed connection (pipeline.connect_pubmed)
and the TogoMCP/OLS4 connections (hpo_mondo_extraction) both import it from here.
"""

try:
    from mcp.client.streamable_http import streamable_http_client
except ImportError:
    from mcp.client.streamable_http import streamablehttp_client as streamable_http_client

__all__ = ["streamable_http_client"]
