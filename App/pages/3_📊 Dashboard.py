import streamlit as st


import streamlit as st
import pandas as pd
import numpy as np

st.set_page_config(page_title="Dashboard", layout="wide")
st.title("📊 Dashboard Page")

# =======================
# Sample Metrics at Top
# =======================
col1, col2, col3, col4 = st.columns(4)

with col1:
    st.metric("Total Users", "1,245", "+12%")

with col2:
    st.metric("Revenue", "$58,000", "+8%")

with col3:
    st.metric("New Signups", "320", "+5%")

with col4:
    st.metric("Churn Rate", "2.5%", "-0.3%")

# =======================
# Charts Section
# =======================
# Generate sample data
dates = pd.date_range(start="2025-01-01", periods=30)
data = pd.DataFrame({
    "Date": dates,
    "Sales": np.random.randint(100, 500, size=30),
    "Visitors": np.random.randint(200, 1000, size=30),
})

st.subheader("📈 Sales & Visitors Over Time")
chart_col1, chart_col2 = st.columns(2)

with chart_col1:
    st.line_chart(data.set_index("Date")["Sales"])

with chart_col2:
    st.bar_chart(data.set_index("Date")["Visitors"])

# =======================
# Interactive Controls
# =======================
st.subheader("⚙️ Filters")
filter_col1, filter_col2 = st.columns([1, 2])

with filter_col1:
    min_sales = st.slider("Min Sales", 0, 500, 100)

with filter_col2:
    st.write("Filtered Data")
    st.dataframe(data[data["Sales"] >= min_sales])


