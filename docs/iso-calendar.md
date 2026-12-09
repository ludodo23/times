# Calendar and ISO UTC validation

The supported civil calendar is proleptic Gregorian, years 0001–9999. UTC conversion still requires 1972 or later. Uniform-day calendar conversions reject seconds >= 60; UTC validates leap labels using the selected provider.

TimePoint::from_iso_utc accepts YYYY-MM-DDTHH:MM:SS with optional decimal point and 1–9 digits, followed by Z, a numeric offset ±HH:MM, or no suffix (legacy UTC). Offsets are fixed civil offsets, not named time zones. Offset conversion shifts civil minutes before validating leap seconds. Other ISO forms (week dates, ordinal dates, 24:00, expanded years, comma fractions) are intentionally unsupported.

TimePoint::to_iso_utc(precision) emits UTC with Z and 0–9 fractional digits (default 9). Rounding carries into the next minute/day according to the leap table. Output precision is not a guarantee of absolute time accuracy. Parsing and formatting support the selected TimeContext. Non-finite epochs, observer parameters and DUT1 are rejected at TimePoint boundaries; raw JulianDate and DeltaTime remain lightweight numeric types.

Tests cover invalid fields, Gregorian leap years, offsets, nanosecond fractions and leap-second rounding. C++ execution remains pending.
