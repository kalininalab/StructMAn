class OutputGenerator:
    null_symbol = '-'

    def __init__(self):
        self.columns = []
        self.current_line = []
        self.header_map = {}

    def add_headers(self, headers):
        n = len(self.columns)
        for pos, header in enumerate(headers):
            self.header_map[header] = pos + n
            self.columns.append(header)

    def add_header(self, header):
        self.header_map[header] = len(self.header_map)
        self.columns.append(header)

    def get_header(self):
        header = '\t'.join(self.columns) + '\n'
        return header

    def add_value(self, header, value):
        if value is None:
            value = OutputGenerator.null_symbol
        if not isinstance(value, str):
            value = str(value)

        if header in self.header_map:
            pos = self.header_map[header]
        else:
            self.add_header(header)
            pos = self.header_map[header]
        if len(self.current_line) <= pos:
            self.current_line += [OutputGenerator.null_symbol] * (1 + (pos - len(self.current_line)))
        self.current_line[pos] = value

    def add_block(self, headers, values):
        """Adjacent columns at once: headers (registered together on first use, so they stay
        adjacent) and their values, already strings. For wide groups such as the RIN profile,
        where a dict lookup and a str() per value would dominate writing the row."""
        start = self.header_map.get(headers[0])
        if start is None:
            self.add_headers(headers)
            start = self.header_map[headers[0]]
        end = start + len(headers)
        if len(self.current_line) < end:
            self.current_line += [OutputGenerator.null_symbol] * (end - len(self.current_line))
        self.current_line[start:end] = values

    def pop_values(self) -> list[str]:
        """The current line as its list of value strings, padded to all columns; starts a new line."""
        if len(self.current_line) < len(self.columns):
            self.current_line += [OutputGenerator.null_symbol] * (len(self.columns) - len(self.current_line))
        values = self.current_line
        self.current_line = []
        return values

    def pop_line(self):
        if len(self.current_line) < len(self.columns):
            self.current_line += [OutputGenerator.null_symbol] * (len(self.columns) - len(self.current_line))
        line = '\t'.join(self.current_line) + '\n'
        self.current_line = []
        return line
