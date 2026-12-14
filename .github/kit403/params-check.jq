(.label | type == "string" and test("^[A-Za-z0-9][A-Za-z0-9-]{0,30}$")) and
(.package_commit | type == "string" and test("^[0-9a-f]{40}$")) and
(.stage == "known-answer" or .stage == "lifecycle" or .stage == "counted") and
(.timeout | type == "number" and . >= 10 and . <= 350) and
(.jobs | type == "array" and length >= 1 and length <= 60 and (map(.id) | length == (unique | length)) and all(
  (.id | type == "string" and test("^[A-Za-z0-9][A-Za-z0-9-]{0,40}$")) and
  (.n == 12 or .n == 24 or .n == 36 or .n == 100) and
  (.cells | type == "string" and test("^[0-9pn/;,-]+$")) and
  (.lifecycle | type == "boolean") and (.failing | type == "boolean") and
  (.deadline | type == "number" and . > 0)))
