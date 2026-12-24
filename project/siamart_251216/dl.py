from datetime import datetime, timedelta, timezone

def generate_discord_timestamps(hours_list, base_unix_timestamp=None):
    """
    Generate Discord timestamps from a base Unix timestamp.

    Parameters:
        hours_list (list[int | float]):
            Hours to add to the base timestamp.

        base_unix_timestamp (int | None):
            Starting Unix timestamp.
            If None, current UTC time is used.
    """

    # Use provided timestamp or current time
    if base_unix_timestamp is None:
        base_time = datetime.now(timezone.utc)
    else:
        base_time = datetime.fromtimestamp(base_unix_timestamp, tz=timezone.utc)

    print(f"Base Unix Timestamp: {int(base_time.timestamp())}")
    print("=" * 50)

    for hours in hours_list:
        future_time = base_time + timedelta(hours=hours)
        unix_timestamp = int(future_time.timestamp())

        print(f"{hours} hours after base time:")
        print(f"R: <t:{unix_timestamp}:R>")
        print(f"command: .schedule <t:{unix_timestamp}:s> .pp")
        print(f"s: <t:{unix_timestamp}:s>")
        print("-" * 50)


# Example usage
times = [48-24, 48-6, 48-2, 48]

# Example base timestamp
base_timestamp = 1778104800

generate_discord_timestamps(times, base_timestamp)