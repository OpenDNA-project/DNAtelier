"""Which certificates HTTPS trusts, for every online feature (NCBI, IDT, the PDB, AlphaFold DB, track hubs, the updater).

Python alone reads only the root certificates already installed in the operating system's store. On Windows a root is
installed the first time a browser meets it, so a machine that never opened a site (RCSB, for one) has no such root and every
request to it ended in CERTIFICATE_VERIFY_FAILED. `use_system_certificates` makes the whole process trust the system's own store (the one
the browser uses, with the roots a company proxy adds) through `truststore`; where that is not possible it falls back to the
`certifi` list. Nothing is made less strict: a real certificate failure (expired, self-signed) is still refused.

`check_hosts` is the self-test's answer to "why does an online feature fail": it tries the TLS handshake with each service.
"""
import ssl
import urllib.error
import urllib.request

import project

SOURCE = ""   # "system", "certifi" or "" (neither: Python's own default), see use_system_certificates
# The services the online features use. An HTTP error status (the root of rest.uniprot.org answers 403) still proves the handshake.
HOSTS = (
    "https://search.rcsb.org/", "https://data.rcsb.org/", "https://alphafold.ebi.ac.uk/", "https://rest.uniprot.org/",
    "https://www.ebi.ac.uk/interpro/api/", "https://eutils.ncbi.nlm.nih.gov/",
)


def use_system_certificates():
    """Trust the system's certificates for every HTTPS request of this process (call once, at start-up). Returns what is used:
    "system", "certifi" or "" when neither could be set up."""
    global SOURCE
    try:
        import truststore
        truststore.inject_into_ssl()
        SOURCE = "system"
    except Exception:   # not installed, or a platform it does not support: the bundled list still beats a failing request
        try:
            import certifi
            ssl._create_default_https_context = lambda: ssl.create_default_context(cafile=certifi.where())
            SOURCE = "certifi"
        except Exception:
            SOURCE = ""
    return SOURCE


def check_host(url, timeout=10):
    """(passed, what happened) for the TLS handshake with `url`. Any answer of the server passes; a certificate refusal or no
    connection does not."""
    request = urllib.request.Request(url, headers={"User-Agent": f"{project.NAME}/{project.VERSION}"})
    try:
        urllib.request.urlopen(request, timeout=timeout).close()
        return True, "certificate accepted"
    except urllib.error.HTTPError:
        return True, "certificate accepted (the server answered with an error status, which does not matter here)"
    except (urllib.error.URLError, OSError) as e:
        reason = getattr(e, "reason", e)
        if isinstance(reason, ssl.SSLCertVerificationError):
            return False, f"certificate refused: {reason.verify_message or reason}"
        return False, f"could not connect: {reason}"


def check_hosts(urls=HOSTS, timeout=10):
    """[(host, passed, what happened)] for each of `urls`, in order."""
    return [(url.split("/")[2], *check_host(url, timeout)) for url in urls]
