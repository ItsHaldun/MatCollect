FROM python:3.13-slim

COPY --from=ghcr.io/astral-sh/uv:0.13.4 /uv /usr/local/bin/uv

WORKDIR /app
ENV UV_COMPILE_BYTECODE=1 \
    UV_LINK_MODE=copy \
    UV_PYTHON_DOWNLOADS=never

# Dependencies first, so this layer is cached until the lockfile changes
COPY pyproject.toml uv.lock ./
RUN uv sync --locked --no-install-project

COPY src/ ./src/
COPY pages/ ./pages/
COPY assets/ ./assets/
COPY .streamlit/ ./.streamlit/
COPY app.py .
RUN uv sync --locked

ENV APP_DIR=/app \
    PATH="/app/.venv/bin:$PATH"

EXPOSE 8501

CMD ["matcollect"]
