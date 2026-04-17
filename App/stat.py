import streamlit as st
import json
from streamlit.components.v1 import html

st.title("D3 Timeline: Time After First Meeting")

# Example data
data = [
    {"decade": "1970s", "months": 2},
    {"decade": "1970s", "months": 600},
    {"decade": "2010s", "months": 180},
    {"decade": "2010s", "months": 240},
]
data_json = json.dumps(data)

# Notice: this is a plain string, not an f-string
html_template = """
<html>
<head>
  <script src="https://cdn.jsdelivr.net/npm/d3@7"></script>
</head>
<body>
  <div id="chart"></div>
  <script>
    const data = DATA_PLACEHOLDER;
    const margin = {top:20,right:20,bottom:40,left:60};
    const width = 800 - margin.left - margin.right;
    const height = 400 - margin.top - margin.bottom;

    const svg = d3.select("#chart")
      .append("svg")
      .attr("viewBox", `0 0 ${width + margin.left + margin.right} ${height + margin.top + margin.bottom}`)
      .style("width", "100%")
      .append("g")
      .attr("transform", `translate(${margin.left},${margin.top})`);

    const x = d3.scalePoint()
      .domain([...new Set(data.map(d => d.decade))])
      .range([0, width])
      .padding(0.5);

    const y = d3.scaleLinear()
      .domain([0, d3.max(data, d => d.months)])
      .nice()
      .range([height, 0]);

    const color = d3.scaleOrdinal()
      .domain(x.domain())
      .range(["steelblue","tomato","green","purple"]);

    svg.append("g")
      .attr("transform", `translate(0,${height})`)
      .call(d3.axisBottom(x));

    svg.append("g")
      .call(d3.axisLeft(y).ticks(6).tickFormat(d => d + " mo"));

    svg.selectAll("circle")
      .data(data).join("circle")
      .attr("cx", d => x(d.decade))
      .attr("cy", d => y(d.months))
      .attr("r", 4)
      .attr("fill", d => color(d.decade))
      .attr("opacity", 0.7);
  </script>
</body>
</html>
"""

# Insert JSON data safely
html_code = html_template.replace("DATA_PLACEHOLDER", data_json)

# Render in Streamlit
html(html_code, height=450)
