"""Tests for the slack utility module."""

from typing import Dict, List
from unittest.mock import patch

import pytest

from gnomad.utils.slack import SlackClient


def _member(user_id: str, display_name: str) -> Dict:
    """Build a minimal ``users.list`` member record."""
    return {
        "id": user_id,
        "deleted": False,
        "is_bot": False,
        "profile": {"display_name": display_name},
    }


def _make_client(pages: List[List[Dict]]) -> SlackClient:
    """Build a SlackClient whose mocked WebClient serves ``pages`` of members."""
    with patch("gnomad.utils.slack.WebClient") as web_client:
        client = SlackClient("token")
    mock = web_client.return_value
    mock.users_list.side_effect = [
        {
            "members": members,
            "response_metadata": {
                "next_cursor": "" if i == len(pages) - 1 else f"c{i}"
            },
        }
        for i, members in enumerate(pages)
    ]
    mock.conversations_open.side_effect = lambda users: {
        "channel": {"id": f"D-{users[0]}"}
    }
    return client


class TestGetDirectMessageChannel:
    """Test SlackClient._get_direct_message_channel recipient resolution."""

    def test_member_id(self) -> None:
        """Test that a member ID resolves to that user, not a display-name match."""
        # U2's display name is set to U1's member ID.
        client = _make_client([[_member("U1", "alice"), _member("U2", "U1")]])
        assert client._get_direct_message_channel("@U1") == "D-U1"

    def test_unique_display_name_across_pages(self) -> None:
        """Test that a unique display name on a later page still resolves."""
        client = _make_client([[_member("U1", "alice")], [_member("U2", "bob")]])
        assert client._get_direct_message_channel("@bob") == "D-U2"
        assert client._client.users_list.call_args_list[1].kwargs["cursor"] == "c0"

    def test_duplicate_display_name(self) -> None:
        """Test that a display name shared by two users raises instead of guessing."""
        client = _make_client([[_member("U1", "alice")], [_member("U2", "alice")]])
        with pytest.raises(ValueError, match="matches 2 users"):
            client._get_direct_message_channel("@alice")
        client._client.conversations_open.assert_not_called()

    def test_unknown_user(self) -> None:
        """Test that an unknown recipient raises."""
        client = _make_client([[_member("U1", "alice")]])
        with pytest.raises(ValueError, match="not found"):
            client._get_direct_message_channel("@carol")
