import altair as alt


def my_theme():

    return {"width": 400, "height": 300, "config": {"axis": {"grid": False}}}


def register_theme():
    alt.themes.register("my_theme", my_theme)
    alt.themes.enable("my_theme")
