"""Keep the user-facing and archived imports on the very same implementation."""
import picn
import pries


def test_public_interface():
    assert pries.DISPLAY_NAME == "PRIES"
    assert pries.fit_response is picn.fit_response
    assert pries.transfer_response is picn.transfer_response
    assert pries.display_name("PICN-Ridge") == "PRIES"
    assert pries.display_name("OLS") == "OLS"
